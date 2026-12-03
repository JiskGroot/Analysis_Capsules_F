% bl_arousal.m
% Arousal control for the RT split, Nilson: does the attention-INDEPENDENT
% activity differ between the fastest and slowest 25% of trials? Set DATASET =
% 'lines' / 'thick2' and VARIANT = 'all' / 'nonant' (default: all four).
%
% Same trial split as rt_q25_matched.m: RT re go, block means removed, fastest
% and slowest round(n/4) correct trials WITHIN each stimulus ('nonant' first
% drops anticipatory saccades, RT < 100 ms), so both groups contain every
% stimulus equally often.
%
% Activity per site and group = mean over stimuli (equal weights) of the
% stimulus means. Every image appears with the target on either arm, so this
% average pools target and distractor roles: it carries the visual response but
% no attentional (T-D) signal. All responsive sites of an area (SNR > 0.7), not
% only those with an RF on an arm. Two versions:
%   level : normMUA with day offsets removed (site x bin), no per-trial
%           baseline -> tests the pre-stimulus baseline (-200..0 ms)
%   evoked: per-trial baseline (-200..0) removed, then day offsets -> tests the
%           visual response 40-100 (transient), 100-300 and 300-500 ms
% Fast-slow differences are compared with the late T-D difference of
% rt_q25_matched (rtm_<DS>_<VAR>.mat) when that file exists.
%
% P: fast/slow labels permuted within stimulus (P is centred on the null mean).
% CIs: bootstrap of trials within stimulus x group, then sites.
%
% Output: results_thick/behaviour_link/bl_arousal_<DS>_<VAR>.mat and
%         bl_arousal_<DS>_<VAR>.pdf/.png

if exist('DATASET', 'var'), DSS = {DATASET}; else, DSS = {'lines', 'thick2'}; end
if exist('VARIANT', 'var'), VARS = {VARIANT}; else, VARS = {'all', 'nonant'}; end
if ~exist('N_BOOT', 'var'), N_BOOT = 500; end
if ~exist('N_PERM', 'var'), N_PERM = 1000; end
ANT_MS = 100;  SNR_THR = 0.7;
WIN = struct('name', {'baseline', 'transient', 'early', 'late'}, 'lim', {[-200 0], [40 100], [100 300], [300 500]}, ...
             'ver', {'level', 'evoked', 'evoked', 'evoked'});
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'joint_analyses'));
rtDir  = fullfile(here, '..', '..', '..', '..', 'results_thick', 'saccade_rt');
outDir = fullfile(here, '..', '..', '..', '..', 'results_thick', 'behaviour_link');
if ~exist(outDir, 'dir'), mkdir(outDir); end
St = load(fullfile(rtDir, 'sacc_times_N.mat'), 'S');

for dsi = 1:numel(DSS)
    DS = DSS{dsi};
    D = jl_load('N', DS);
    A = D.A;  tC = D.tC;  nB = D.nB;  nTr = numel(D.trRows);
    stimTr = D.stimTr;  dayTr = D.dayTr;  blkTr = dayTr * 10 + A(D.trRows, 10);
    rt = St.S.(DS).rt_go_ms(D.trRows);
    EX = site_session_exclusions("N");
    sitesAll = find(ismember(D.chArea, 1:3) & D.SNRch > SNR_THR);
    Xs = D.X(sitesAll, :, :);
    for i = 1:height(EX)
        r = find(sitesAll == EX.siteGlobal(i));
        if ~isempty(r), Xs(r, dayTr == EX.day(i), :) = NaN; end
    end
    XV = struct('level', Xs, 'evoked', Xs - mean(Xs(:, :, tC < 0), 3, 'omitnan'));
    for v = {'level', 'evoked'}
        Y = XV.(v{1});  gm = mean(Y, 2, 'omitnan');                     % keep the response shape:
        for d = unique(dayTr)'                                         % only day offsets removed
            ii = dayTr == d;  Y(:, ii, :) = Y(:, ii, :) - mean(Y(:, ii, :), 2, 'omitnan') + gm;
        end
        XV.(v{1}) = Y;
    end
    clear Xs Y
    [~, ~, gb] = unique(blkTr);
    mb = accumarray(gb, rt, [], @mean);  rRes = rt - mb(gb);

    for vi = 1:numel(VARS)
        VAR = VARS{vi};  rng(47);
        elig = true(nTr, 1);  if strcmp(VAR, 'nonant'), elig = rt >= ANT_MS; end
        lab = zeros(nTr, 1);
        for k = 1:D.nStim
            ii = find(stimTr == k & elig);  n = numel(ii);
            if n < 2, continue; end
            nT = max(1, round(n / 4));  [~, o] = sort(rRes(ii));
            lab(ii(o(1:nT))) = 1;  lab(ii(o(end-nT+1:end))) = 2;
        end
        comp = struct();
        for g = 1:2
            comp(g).n = sum(lab == g);  comp(g).medRT = median(rt(lab == g));  comp(g).pAnt = mean(rt(lab == g) < ANT_MS);
        end
        fprintf('\n[%s %s] fast n=%d median RT %.0f ms (%.0f%% antic.) | slow n=%d median %.0f ms (%.0f%% antic.)\n', DS, VAR, ...
            comp(1).n, comp(1).medRT, 100 * comp(1).pAnt, comp(2).n, comp(2).medRT, 100 * comp(2).pAnt);
        tails = find(lab > 0);  strata = stimTr(tails);  sg = findgroups(stimTr, lab);

        RES = struct();
        for ai = 1:3
            rows = find(D.chArea(sitesAll) == ai);  nS = numel(rows);
            P = struct();
            for v = {'level', 'evoked'}
                [X2, V2] = prep(XV.(v{1})(rows, :, :));
                core = @(labels, wts) group_traces(X2, V2, nS, nB, labels, wts, stimTr, D.nStim);
                G = core(lab, ones(nTr, 1));                              % nS x nB x 2
                ok = all(isfinite(G(:, tC > -200 & tC < 500, :)), [2 3]);
                P.(v{1}) = struct('G', G, 'ok', ok, 'X2', X2, 'V2', V2);
            end
            ok = P.level.ok & P.evoked.ok;  nOK = nnz(ok);
            summ = @(Gl, Ge, w) summarise(Gl(ok, :, :), Ge(ok, :, :), w, tC, WIN);
            O = summ(P.level.G, P.evoked.G, ones(nOK, 1));

            nullW = nan(N_PERM, numel(WIN));  nullT = nan(N_PERM, nB);
            for p = 1:N_PERM
                lp = lab;  lp(tails) = permute_within(lab(tails), strata);
                Gl = group_traces(P.level.X2, P.level.V2, nS, nB, lp, ones(nTr, 1), stimTr, D.nStim);
                Ge = group_traces(P.evoked.X2, P.evoked.V2, nS, nB, lp, ones(nTr, 1), stimTr, D.nStim);
                Q = summ(Gl, Ge, ones(nOK, 1));  nullW(p, :) = Q.dWin;  nullT(p, :) = Q.dTrace;
            end
            bW = nan(N_BOOT, numel(WIN));  bT = nan(N_BOOT, nB);  bTr = nan(N_BOOT, nB, 2);  bRel = nan(N_BOOT, numel(WIN));
            for b = 1:N_BOOT
                wts = boot_weights(sg);
                pick = randi(nOK, nOK, 1);  cnt = accumarray(pick, 1, [nOK 1]);
                Gl = group_traces(P.level.X2, P.level.V2, nS, nB, lab, wts, stimTr, D.nStim);
                Ge = group_traces(P.evoked.X2, P.evoked.V2, nS, nB, lab, wts, stimTr, D.nStim);
                Q = summ(Gl, Ge, cnt);
                bW(b, :) = Q.dWin;  bT(b, :) = Q.dTrace;  bTr(b, :, :) = Q.trace;  bRel(b, :) = Q.relWin;
            end
            R = O;
            R.area = D.areaNames{ai};  R.nSites = nOK;
            R.P_win = arrayfun(@(j) perm_p(O.dWin(j), nullW(:, j)), 1:numel(WIN));
            R.nullMeanWin = mean(nullW, 1, 'omitnan');  R.nullMeanTrace = mean(nullT, 1, 'omitnan');
            R.CI_win = prctile(bW, [2.5 97.5]);  R.CI_rel = prctile(bRel, [2.5 97.5]);
            R.CI_dTrace = prctile(bT, [2.5 97.5]);  R.CI_trace = prctile(bTr, [2.5 97.5]);
            % pointwise permutation P per bin (for display only)
            R.P_trace = arrayfun(@(t) perm_p(O.dTrace(t), nullT(:, t)), 1:nB);
            RES(ai).R = R;
            fprintf('[%s %s %s] %d sites; evoked peak %.3f\n', DS, VAR, R.area, nOK, O.peak);
            for j = 1:numel(WIN)
                fprintf('   %-9s %4d..%3d ms (%s): fast %+.4f slow %+.4f  d %+.4f [%+.4f %+.4f] (null %+.4f) P=%.3f | d/peak %+.1f%% [%+.1f %+.1f]\n', ...
                    WIN(j).name, WIN(j).lim, WIN(j).ver, O.win(j, 1), O.win(j, 2), O.dWin(j), R.CI_win(:, j), ...
                    R.nullMeanWin(j), R.P_win(j), 100 * O.relWin(j), 100 * R.CI_rel(:, j));
            end
        end
        % late T-D difference of the matched analysis, for scale
        TD = struct('area', {}, 'dLate', {}, 'P', {});
        fm = fullfile(rtDir, sprintf('rtm_%s_%s.mat', DS, VAR));
        if exist(fm, 'file')
            Rm = load(fm, 'RES');
            for ai = 1:3, TD(ai) = struct('area', Rm.RES(ai).R.area, 'dLate', Rm.RES(ai).R.dLateAll, 'P', Rm.RES(ai).R.P_dLateAll); end
        end
        save(fullfile(outDir, sprintf('bl_arousal_%s_%s.mat', DS, VAR)), 'RES', 'TD', 'tC', 'lab', 'rt', 'comp', 'DS', 'VAR', ...
            'WIN', 'N_BOOT', 'N_PERM', 'ANT_MS', 'SNR_THR');
        bl_arousal_figure(outDir, DS, VAR);
    end
    clear D XV
end

%% ===================================================================================
function S = summarise(Gl, Ge, w, tC, WIN)
% Weighted site means of fast/slow traces and window values.
mw = @(G) squeeze(sum(G .* w, 1, 'omitnan') ./ sum(isfinite(G) .* w, 1));   % nB x 2
Tl = mw(Gl);  Te = mw(Ge);
S.trace = Te;  S.dTrace = (Te(:, 1) - Te(:, 2))';
S.traceLevel = Tl;
S.win = nan(numel(WIN), 2);
for j = 1:numel(WIN)
    k = tC >= WIN(j).lim(1) & tC < WIN(j).lim(2);
    if strcmp(WIN(j).ver, 'level'), S.win(j, :) = mean(Tl(k, :), 1); else, S.win(j, :) = mean(Te(k, :), 1); end
end
S.dWin = (S.win(:, 1) - S.win(:, 2))';
% size of the visual response (mean of both groups, evoked, 40-500 ms peak)
kk = tC > 0 & tC < 500;  pm = mean(Te(kk, :), 2);
S.peak = max(pm);  S.relWin = S.dWin / S.peak;
end

function G = group_traces(X2, valid, nS, nB, labels, wts, stimTr, nStim)
% Site x bin x group: mean over stimuli present in both groups of the
% weighted stimulus means (each stimulus weighted equally).
G = nan(nS, nB, 2);  M = cell(2, 1);  has = false(nStim, 2);
for g = 1:2
    inG = labels == g & wts > 0;
    Z = sparse(find(inG), stimTr(inG), wts(inG), numel(labels), nStim);
    Mg = (X2 * Z) ./ (valid * Z);  Mg(~isfinite(Mg)) = NaN;
    M{g} = Mg;  has(:, g) = full(any(Z, 1))';
end
both = all(has, 2);
for g = 1:2
    G(:, :, g) = reshape(mean(M{g}(:, both), 2, 'omitnan'), nS, nB);
end
end

function [X2, V2] = prep(X)
[nU, ~, nB] = size(X);
X2 = double(reshape(permute(X, [1 3 2]), nU * nB, []));
V2 = double(~isnan(X2));  X2(isnan(X2)) = 0;
end

function w = boot_weights(strata)
n = numel(strata);  [ss, ord] = sort(strata(:));
first = [1; find(diff(ss)) + 1];  sz = diff([first; n + 1]);
[~, ~, gi] = unique(ss);
w = accumarray(ord(first(gi) + floor(rand(n, 1) .* sz(gi))), 1, [n 1]);
end

function y = permute_within(x, strata)
y = x;
for s = unique(strata)'
    ii = find(strata == s);  y(ii) = x(ii(randperm(numel(ii))));
end
end

function p = perm_p(obs, null)
null = null(isfinite(null));
p = (1 + sum(abs(null - mean(null)) >= abs(obs - mean(null)))) / (1 + numel(null));
end
