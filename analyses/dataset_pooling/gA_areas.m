%% gA_areas.m
% Group A, attention per area without RF positions (as Fig. 4c, d):
%   modulation = response(P attended, fg 2) - response(S attended, fg 1),
%   same layout, same site; P = the object the targeted V1 RF was placed on.
% Areas:
%   V1 targeted : sites of the targeted V1 array, only in layouts that
%                 targeted their array (their RF is on P by design)
%   V4, IT      : every site with SNR >= SNR_TH, every layout
%                 (N: V4 513-768, IT 769-1024; F: IT 513-832, V4 833-1024)
% Late window 200-500 ms, early check 40-100 ms; no baseline subtraction.
% Site = channel, mean over its layouts; mean over sites. 95% CI:
% hierarchical bootstrap (trials within layout x condition, shared by all
% channels; channels, the same draw for every dataset).
% Inputs: resp_<M>_<DS>.mat (V1) and resp_<M>_<DS>_hi.mat (V4, IT).
% Output: results/dataset_pooling/gA/gA_areas_<M>.png, gA_areas.mat
%
% Inputs (workspace, optional): MONKEYS, SNR_TH, NBOOT, GROUP,
%   F_SPLIT ('code' default | 'table': F IT 513-960, V4 961-1024; outputs *_tsplit*)

if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
if ~exist('SNR_TH', 'var'), SNR_TH = 2; end
if ~exist('NBOOT', 'var'), NBOOT = 1000; end
OUT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
if ~exist('GROUP', 'var'), GROUP = 'A'; end
PFX = ['g' GROUP]; FIG = fullfile(OUT, PFX); if ~isfolder(FIG), mkdir(FIG); end
if GROUP == 'A'
    SETS = {'comp4', 'comp_nat', 'comp_text', 'comp_back100', 'comp_half'};
    LBL = {'comp4', 'comp\_nat', 'comp\_text', 'comp\_back100', 'comp\_half'};
else
    SETS = {'nat_9pos4', 'nat_grid4', 'back_grid4', 'back_grid_half_NEW1'};
    LBL = {'nat\_9pos4', 'nat\_grid4', 'back\_grid4', 'grid\_half'};
end
COLS = [0.35 0.35 0.35; 0.18 0.55 0.34; 0.80 0.52 0.12; 0.20 0.45 0.75; 0.62 0.30 0.55];
AREAS = {'V1 targeted', 'V4', 'IT'};
CHR.N = {1:512, 513:768, 769:1024};
CHR.F = {1:512, 833:1024, 513:832};
if ~exist('F_SPLIT', 'var'), F_SPLIT = 'code'; end   % 'table': surgery table, IT arrays 9-15, V4 array 16
STAG = ''; if strcmp(F_SPLIT, 'table'), CHR.F = {1:512, 961:1024, 513:960}; STAG = '_tsplit'; end
RES = struct();
for M = MONKEYS
    for ai = 1:3
        area = AREAS{ai};
        O = struct('ds', [], 'ch', [], 'm', [], 'me', [], 'l2', [], 'l1', []);
        TC = []; BT = cell(1, numel(SETS)); tbin = [];
        for k = 1:numel(SETS)
            sfx = ''; if ai > 1, sfx = '_hi'; end
            f = fullfile(OUT, sprintf('resp_%s_%s%s.mat', M, SETS{k}, sfx));
            if ~isfile(f), continue; end
            R = load(f);
            if ~isfield(R, 'chans'), R.chans = 1:512; end
            tbin = double(R.tbin);
            st = R.stim; nS = height(st);
            Avg = spdiags(1 ./ st.nTr, 0, nS, nS) * sparse(R.trialStim, 1:numel(R.trialStim), 1, nS, numel(R.trialStim));
            L = double(R.Wlate) * Avg'; E = double(R.Wearly) * Avg';
            key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
            i2 = find(st.fg == 2); i1all = find(st.fg == 1);
            [ff, loc] = ismember(key(i2, :), key(i1all, :), 'rows');
            pairs = [i2(ff), i1all(loc(ff))];
            rowsArea = find(ismember(R.chans, CHR.(M){ai}) & R.SNR_day(:)' >= SNR_TH);
            for j = 1:size(pairs, 1)
                g2 = pairs(j, 1); g1 = pairs(j, 2);
                rows = rowsArea;
                if ai == 1                                     % targeted array only
                    a = st.arr(g2); rows = rows(R.chans(rows) > 64 * (a - 1) & R.chans(rows) <= 64 * a);
                end
                if isempty(rows), continue; end
                n = numel(rows);
                O.ds = [O.ds; k * ones(n, 1)]; O.ch = [O.ch; R.chans(rows)'];
                O.m = [O.m; L(rows, g2) - L(rows, g1)]; O.me = [O.me; E(rows, g2) - E(rows, g1)];
                O.l2 = [O.l2; sub2ind([numel(R.chans) nS], rows', g2 * ones(n, 1))];
                O.l1 = [O.l1; sub2ind([numel(R.chans) nS], rows', g1 * ones(n, 1))];
                TC = [TC; reshape(double(R.stimMean(rows, g2, :) - R.stimMean(rows, g1, :)), n, [])]; %#ok<AGROW>
            end
            BT{k} = struct('W', double(R.Wlate), 'We', double(R.Wearly), 'trialStim', R.trialStim, 'nS', nS);
        end
        if isempty(O.m), continue; end
        dsHave = unique(O.ds)'; nK = numel(dsHave);
        [uch, ~, ci_] = unique(O.ch); nCh = numel(uch); nObs = numel(O.m);
        grp = arrayfun(@(k) O.ds == k, dsHave, 'UniformOutput', false); grp{end + 1} = true(nObs, 1);
        Gm = cellfun(@(g) sparse(ci_(g), find(g), 1, nCh, nObs), grp, 'UniformOutput', false);
        statFun = @(m, cw) cellfun(@(G) wmean(G, m, cw), Gm);
        est = statFun(O.m, ones(nCh, 1)); estE = statFun(O.me, ones(nCh, 1));
        boot = zeros(NBOOT, numel(Gm)); bootE = boot;
        rng(12);
        for b = 1:NBOOT
            mb = zeros(nObs, 1); me = mb;
            for k = dsHave
                [Lb, Eb] = trial_resample(BT{k});
                r = O.ds == k;
                mb(r) = Lb(O.l2(r)) - Lb(O.l1(r)); me(r) = Eb(O.l2(r)) - Eb(O.l1(r));
            end
            cw = accumarray(randi(nCh, nCh, 1), 1, [nCh 1]);
            boot(b, :) = statFun(mb, cw); bootE(b, :) = statFun(me, cw);
        end
        CI = prctile(boot, [2.5 97.5])'; CIE = prctile(bootE, [2.5 97.5])';
        c4 = nan(1, 3);
        if GROUP == 'A' && any(dsHave == 1) && nK > 1
            oth = setdiff(1:nK, find(dsHave == 1));
            d = boot(:, dsHave == 1) - mean(boot(:, oth), 2);
            c4 = [est(dsHave == 1) - mean(est(oth)), prctile(d, [2.5 97.5])];
        end
        % time courses: site mean per dataset and pooled
        tc = zeros(nK + 1, numel(tbin)); tcse = tc; nSite = zeros(1, nK + 1);
        for q = 1:nK + 1
            if q <= nK, r = O.ds == dsHave(q); else, r = true(nObs, 1); end
            [~, ~, si] = unique(O.ch(r)); Tk = TC(r, :);
            s = zeros(max(si), numel(tbin));
            for bb = 1:numel(tbin), s(:, bb) = accumarray(si, Tk(:, bb), [], @mean); end
            tc(q, :) = mean(s, 1); tcse(q, :) = std(s, 0, 1) / sqrt(size(s, 1)); nSite(q) = size(s, 1);
        end
        tag = sprintf('%s_%s', M, strrep(area, ' ', '_'));
        RES.(tag) = struct('M', M, 'area', area, 'ds', dsHave, 'est', est, 'CI', CI, 'estE', estE, 'CIE', CIE, ...
            'c4', c4, 'tc', tc, 'tcse', tcse, 'tbin', tbin, 'nSite', nSite, 'nObs', nObs);
        fprintf('\nmonkey %s, %s: P attended - S attended, site means [95%% CI]\n', M, area);
        for q = 1:nK + 1
            if q <= nK, nm = SETS{dsHave(q)}; else, nm = ['pooled ' GROUP]; end
            fprintf('  %-13s 200-500 %+.3f [%+.3f %+.3f]   40-100 %+.3f [%+.3f %+.3f]   %3d sites\n', nm, est(q), CI(q, :), ...
                estE(q), CIE(q, :), nSite(q));
        end
        if GROUP == 'A', fprintf('  comp4 - mean of the others: %+.3f [%+.3f %+.3f]\n', c4); end
    end
end
save(fullfile(FIG, [PFX '_areas' STAG '.mat']), 'RES', 'SETS', 'SNR_TH', 'NBOOT');

%% figure per monkey: rows = areas; left = per dataset, right = time courses
for M = MONKEYS
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 16 15], 'Visible', 'off', ...
        'DefaultAxesFontName', 'Arial', 'DefaultAxesFontSize', 7, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off');
    for ai = 1:3
        tag = sprintf('%s_%s', M, strrep(AREAS{ai}, ' ', '_'));
        if ~isfield(RES, tag), continue; end
        X = RES.(tag); nK = numel(X.ds);
        ax = subplot(3, 2, 2 * ai - 1); hold(ax, 'on');
        for q = 1:nK + 1
            if q <= nK, col = COLS(X.ds(q), :); else, col = [0 0 0]; end
            errorbar(ax, q, X.est(q), X.est(q) - X.CI(q, 1), X.CI(q, 2) - X.est(q), 'o', 'Color', col, ...
                'MarkerFaceColor', col, 'MarkerSize', 4, 'LineWidth', 1);
        end
        yline(ax, 0, 'Color', [.78 .78 .78]);
        set(ax, 'XTick', 1:nK + 1, 'XTickLabel', [LBL(X.ds) {'pooled'}], 'XLim', [0.5 nK + 1.5]);
        if ai == 3, xtickangle(ax, 40); else, set(ax, 'XTickLabel', []); end
        ylabel(ax, sprintf('%s: 200-500 ms', AREAS{ai}));
        title(ax, sprintf('%s (%d sites)', AREAS{ai}, X.nSite(end)), 'FontWeight', 'normal');
        ax = subplot(3, 2, 2 * ai); hold(ax, 'on');
        for q = 1:nK, plot(ax, X.tbin, X.tc(q, :), 'Color', COLS(X.ds(q), :), 'LineWidth', 0.8); end
        fill(ax, [X.tbin fliplr(X.tbin)], [X.tc(end, :) + X.tcse(end, :) fliplr(X.tc(end, :) - X.tcse(end, :))], 'k', ...
            'FaceAlpha', 0.15, 'EdgeColor', 'none');
        plot(ax, X.tbin, X.tc(end, :), 'k', 'LineWidth', 1.5);
        yline(ax, 0, 'Color', [.78 .78 .78]); xline(ax, 0, ':'); set(ax, 'XLim', [-100 500]);
        if ai == 3, xlabel(ax, 'Time (ms)'); end
        ylabel(ax, 'P attended - S attended');
    end
    sgtitle(fig, sprintf('Monkey %s, group %s: attention per area (95%% CI: trials + sites resampled)', M, GROUP), 'FontSize', 8);
    exportgraphics(fig, fullfile(FIG, sprintf('%s_areas%s_%s.png', PFX, STAG, M)), 'Resolution', 250); close(fig);
end

function s = wmean(G, m, cw)
cnt = full(sum(G, 2)); has = cnt > 0;
sm = full(G * m) ./ max(cnt, 1);
s = sum(cw(has) .* sm(has)) / sum(cw(has));
end

function [L, E] = trial_resample(B)
ids = B.trialStim(:); nt = numel(ids);
cnt = accumarray(ids, 1, [B.nS 1]);
[sid, ord] = sort(ids);
starts = zeros(B.nS, 1); starts(sid(end:-1:1)) = nt:-1:1;
draw = ord(starts(sid) - 1 + ceil(rand(nt, 1) .* cnt(sid)));
Gs = sparse(sid, 1:nt, 1 ./ cnt(sid), B.nS, nt);
L = B.W(:, draw) * Gs.'; E = B.We(:, draw) * Gs.';
end
