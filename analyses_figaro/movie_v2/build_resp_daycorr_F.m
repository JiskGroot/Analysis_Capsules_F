% build_resp_daycorr_F.m — day-corrected response summaries for the Figaro
% lines movies (movie_v2). The original Resp_/SNR_capsules_F_d12.mat files are
% not touched.
%
% Why: the lines set was recorded on 3 days (ALLMAT col 10) with ~4 trials per
% stimulus per day, and day 1 lacks 21 stimuli. A per-site offset between days
% then leaks into T - D whenever a quartet's target and distractor trials are
% spread differently over days (the thick2 analyses showed this can make
% attention "decodable" before stimulus onset).
%
% Correction (per channel, per time window): subtract each day's mean over the
% stimuli recorded on every day, add back the across-day mean, then pool the
% days trial-weighted per stimulus. Stimulus-specific structure (T vs D, colour,
% geometry) is untouched; only additive day offsets are removed.
%
% Outputs (cfg.matDir):
%   Resp_capsules_F_d12_byDay.mat     per-day means, 70 x 10-ms windows (single)
%   Resp_capsules_F_d12_daycorr.mat   struct R, same layout as Resp_capsules_F_d12.mat
%   SNR_capsules_F_d12_daycorr.mat    struct R, same layout as SNR_capsules_F_d12.mat
%   daycorr_check_F.txt               pre-stimulus T - D before/after correction

root = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
addpath(genpath(fullfile(root, 'Analysis_Capsules-main', 'core')));
addpath(genpath(fullfile(root, 'Analysis_Capsules-main', 'utils')));
addpath(fullfile(root, 'Analysis_Capsules-main', 'analyses_figaro', 'movie_v2'));
cfg = config_figaro();
dayCol = 10;
m1 = matfile(fullfile(cfg.dataRoot, 'Figaro', 'ObjAtt_lines_normMUA.mat'));
m2 = matfile(fullfile(cfg.dataRoot, 'Figaro', 'ObjAtt_lines_MUA_trials.mat'));
A = m2.ALLMAT;  days = unique(A(:, dayCol))';  nDay = numel(days);
nS = max(A(:, 1));

S0 = load(fullfile(cfg.matDir, 'Resp_capsules_F_d12.mat'), 'R');  R0 = S0.R;
S3 = load(fullfile(cfg.matDir, 'SNR_capsules_F_d12.mat'), 'R');   R30 = S3.R;
winResp = R0.timeWindows;  win3 = R30.timeWindows;
fprintf('Resp windows: %d (%d..%d ms); SNR windows: %s\n', size(winResp, 1), winResp(1), winResp(end), mat2str(win3));

byDayFile = fullfile(cfg.matDir, 'Resp_capsules_F_d12_byDay.mat');
if exist(byDayFile, 'file') == 2
    B = load(byDayFile);
else
    B = struct('days', days, 'winResp', winResp, 'win3', win3);
    B.mResp = zeros(1024, nS, size(winResp, 1), nDay, 'single');  B.sqResp = B.mResp;
    B.m3 = zeros(1024, nS, size(win3, 1), nDay, 'single');  B.sq3 = B.m3;
    B.nt = zeros(nS, nDay);
    for di = 1:nDay
        fprintf('day %d ...\n', days(di));
        [ma, msq, nt] = avg_byStim(m1, m2, [winResp; win3], 'days', days(di), 'dayCol', dayCol, 'expectedMaxStim', nS, 'verbose', false);
        nR = size(winResp, 1);
        B.mResp(:, :, :, di) = ma(:, :, 1:nR);  B.sqResp(:, :, :, di) = msq(:, :, 1:nR);
        B.m3(:, :, :, di) = ma(:, :, nR+1:end);  B.sq3(:, :, :, di) = msq(:, :, nR+1:end);
        B.nt(:, di) = nt(:);
    end
    save(byDayFile, '-struct', 'B', '-v7.3');
end

common = all(B.nt > 0, 2);
fprintf('stimuli recorded on every day: %d of %d\n', nnz(common), nS);
R  = day_correct(R0,  B.mResp, B.sqResp, B.nt, common);
R3 = day_correct(R30, B.m3,    B.sq3,    B.nt, common);
R.dayCorrection = 'per-day offset over common stimuli removed (build_resp_daycorr_F.m)';  R3.dayCorrection = R.dayCorrection;
save(fullfile(cfg.matDir, 'Resp_capsules_F_d12_daycorr.mat'), 'R', '-v7.3');
Rresp = R;  R = R3;
save(fullfile(cfg.matDir, 'SNR_capsules_F_d12_daycorr.mat'), 'R', '-v7.3');

%% ---- check: pre-stimulus T - D per site x layout quartet, before and after ----
Q = lines_quartets_F(cfg);
fid = fopen(fullfile(cfg.matDir, 'daycorr_check_F.txt'), 'w');
pr = @(varargin) dual_print(fid, varargin{:});
pr('Pre-stimulus (-150..0 ms) and late (300..500 ms) T - D per site x layout (18 layouts, 12 stimuli each)\n');
pr('normalised by each site''s visual response (40..200 ms minus baseline); sites with visual SNR >= 0.5\n\n');
areas = {'V1', 1:512, 'Tall_V1_lines_F.mat', 'Tall_V1'; 'V4', 833:1024, 'Tall_V4_lines_F.mat', 'Tall_V4'; 'IT', 513:832, 'Tall_IT_lines_F.mat', 'Tall_IT'};
tR = mean(winResp, 2);
pre = tR > -150 & tR < 0;  vis = tR > 40 & tR < 200;  late = tR > 300 & tR < 500;
for ai = 1:3
    St = load(fullfile(cfg.matDir, areas{ai, 3}));  Tall = St.(areas{ai, 4});
    ch = areas{ai, 2};
    if isfield(St, 'RFrange'), ch = St.RFrange(:)'; end           % table rows are area-local
    for v = 1:2
        if v == 1, X = R0.meanAct; lab = 'pooled (original)'; else, X = Rresp.meanAct; lab = 'day-corrected'; end
        base = mean(mean(X(ch, :, pre), 3), 2, 'omitnan');
        scl = mean(mean(X(ch, :, vis), 3), 2, 'omitnan') - base;
        sd0 = std(mean(X(ch, :, pre), 3), 0, 2, 'omitnan');
        ok = scl ./ max(sd0, eps) >= 0.5 & scl > 0;
        tdPre = [];  tdLate = [];
        for q = 1:numel(Q)
            [isT, isD] = quartet_sides(Tall, Q(q).stims, 1:numel(ch));
            good = ok & sum(isT, 2) > 0 & sum(isD, 2) > 0;
            if ~any(good), continue; end
            xp = (mean(X(ch, Q(q).stims, pre), 3) - base) ./ scl;  xl = (mean(X(ch, Q(q).stims, late), 3) - base) ./ scl;
            tdPre  = [tdPre;  sum(xp(good, :) .* isT(good, :), 2) ./ sum(isT(good, :), 2) - sum(xp(good, :) .* isD(good, :), 2) ./ sum(isD(good, :), 2)]; %#ok<AGROW>
            tdLate = [tdLate; sum(xl(good, :) .* isT(good, :), 2) ./ sum(isT(good, :), 2) - sum(xl(good, :) .* isD(good, :), 2) ./ sum(isD(good, :), 2)]; %#ok<AGROW>
        end
        pr('%s %-18s n = %4d site x layout | pre T-D %+.4f (SD %.3f, t = %+.1f) | late T-D %+.4f (SD %.3f)\n', areas{ai, 1}, lab, numel(tdPre), ...
            mean(tdPre), std(tdPre), mean(tdPre) / (std(tdPre) / sqrt(numel(tdPre))), mean(tdLate), std(tdLate));
    end
end
pr('\ntrials per day x attention (col 4): %s\n', mat2str(arrayfun(@(d, a) nnz(A(:, dayCol) == d & A(:, 4) == a), repmat(days', 1, 2), repmat([1 2], nDay, 1))));
fclose(fid);
disp('done');

function Rc = day_correct(Rref, M, SQ, nt, common)
% remove additive day offsets (computed over stimuli present on all days)
nDay = size(M, 4);  M = double(M);  SQ = double(SQ);
off = zeros(size(M, 1), 1, size(M, 3), nDay);
for d = 1:nDay, off(:, 1, :, d) = mean(M(:, common, :, d), 2, 'omitnan'); end
ref = mean(off, 4);
num = 0;  numSq = 0;  den = zeros(1, size(M, 2));
for d = 1:nDay
    w = reshape(nt(:, d), 1, [], 1);
    Md = M(:, :, :, d) - off(:, :, :, d) + ref;
    % E[(x - c)^2] = E[x^2] - 2c E[x] + c^2 with c = off - ref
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

function [isT, isD] = quartet_sides(Tall, stims, rows)
isT = false(numel(rows), numel(stims));  isD = isT;
for j = 1:numel(stims)
    T = Tall(stims(j)).T;  a = string(T.assignment(rows));  ov = T.overlap(rows) ~= 0;
    isT(:, j) = a == "target" & ~ov;  isD(:, j) = a == "distractor" & ~ov;
end
end

function dual_print(fid, varargin)
fprintf(varargin{:});  fprintf(fid, varargin{:});
end
