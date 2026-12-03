% rt_q25_matched.m
% Fastest vs slowest 25% of saccadic RT with matched locations on the
% capsules, Nilson. Set DATASET = 'lines' / 'thick2' and VARIANT = 'all' /
% 'nonant' (default: lines then thick2, both variants).
%
% Why: with a global 25% split, stimuli (and so RF positions along the
% capsules) enter the fast and slow groups unequally; because T-D onset grows
% with distance from the cue, that alone changes the pooled onset.
%
% Design
%  1. RT re go cue, block means removed; tails formed WITHIN each stimulus:
%     its fastest and slowest round(n/4) correct trials (n >= 2). Every
%     stimulus contributes the same number of trials to both groups.
%     'nonant' first drops anticipatory saccades (RT < 100 ms).
%  2. Units = (site, image) with an RF on one arm; T-D per unit = target-role
%     minus distractor-role stimulus means (each stimulus weighted equally),
%     per-trial baseline, per-site day-centring. ONE fixed unit set (valid in
%     both groups) and equal unit weights in both groups.
%  3. Units binned by distance from the junction in object widths (GC; tertiles
%     per area). Onset t0 per bin x group (shared-slope logistic, 0-500 ms);
%     model t0 = a_g + b_g * GC: fast-slow difference in slope (propagation
%     speed) and mean onset shift; also late (300-500 ms) T-D per bin.
%  4. P: fast/slow labels permuted within stimulus. CIs: bootstrap of trials
%     within stimulus x group, then sites.
%
% Output: results_thick/saccade_rt/rtm_<DATASET>_<VARIANT>.mat, rtm_fig_<DATASET>_<VARIANT>.pdf/.png

if exist('DATASET', 'var'), DSS = {DATASET}; else, DSS = {'lines', 'thick2'}; end
if exist('VARIANT', 'var'), VARS = {VARIANT}; else, VARS = {'all', 'nonant'}; end
if ~exist('N_BOOT', 'var'), N_BOOT = 500; end
if ~exist('N_PERM', 'var'), N_PERM = 1000; end
FIT_WIN = [0 500];  LATE_WIN = [300 500];  ANT_MS = 100;  SNR_THR = 0.7;  N_DBINS = 3;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'joint_analyses'));
outDir = fullfile(here, '..', '..', '..', '..', 'results_thick', 'saccade_rt');
St = load(fullfile(outDir, 'sacc_times_N.mat'), 'S');

for dsi = 1:numel(DSS)
    DS = DSS{dsi};
    D = jl_load('N', DS);
    A = D.A;  tC = D.tC;  nB = D.nB;  nTr = numel(D.trRows);
    stimTr = D.stimTr;  dayTr = D.dayTr;  blkTr = dayTr * 10 + A(D.trRows, 10);
    rt = St.S.(DS).rt_go_ms(D.trRows);
    X = D.X - mean(D.X(:, :, tC < 0), 3, 'omitnan');
    for d = unique(dayTr)'
        ii = dayTr == d;  X(:, ii, :) = X(:, ii, :) - mean(X(:, ii, :), 2, 'omitnan');
    end
    EX = site_session_exclusions("N");
    for i = 1:height(EX), X(EX.siteGlobal(i), dayTr == EX.day(i), :) = NaN; end
    [~, ~, gb] = unique(blkTr);
    mb = accumarray(gb, rt, [], @mean);  rRes = rt - mb(gb);         % block means removed

    for vi = 1:numel(VARS)
        VAR = VARS{vi};  rng(31);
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

        RES = struct();
        for ai = 1:3
            sites = find(D.chArea == ai & D.SNRch > SNR_THR & any(D.aSite ~= 0, 2));  nS = numel(sites);
            [X2, V2] = prep(X(sites, :, :));
            [us, uq] = find(D.aSite(sites, :) ~= 0);
            uSign = D.aSite(sub2ind(size(D.aSite), sites(us), uq));
            uGC = D.dpx(sub2ind(size(D.dpx), sites(us), uq)) ./ D.wImg(uq);
            core = @(labels, wts) unit_traces(X2, V2, nS, nB, labels, wts, stimTr, D.img, D.role, D.nStim, us, uq, uSign);
            one = ones(nTr, 1);
            Uobs = core(lab, one);                                   % nUnits x nB x 2
            valid = all(isfinite(Uobs(:, tC > 0, :)), [2 3]) & isfinite(uGC);
            us = us(valid);  uq = uq(valid);  uSign = uSign(valid);  uGC = uGC(valid);  Uobs = Uobs(valid, :, :);
            core = @(labels, wts) unit_traces(X2, V2, nS, nB, labels, wts, stimTr, D.img, D.role, D.nStim, us, uq, uSign);
            e = prctile(uGC, linspace(0, 100, N_DBINS + 1));  e(end) = inf;
            uBin = discretize(uGC, e);
            gcBin = accumarray(uBin, uGC, [N_DBINS 1], @mean);
            nUbin = accumarray(uBin, 1, [N_DBINS 1]);

            summ = @(U, w) summarise(U, w, uBin, N_DBINS, gcBin, tC, FIT_WIN, LATE_WIN);
            O = summ(Uobs, ones(numel(us), 1));

            % permutation: labels within stimulus
            nullF = nan(N_PERM, 1);  nullSl = nullF;  nullD0 = nan(N_PERM, N_DBINS);  nullLate = nullD0;  nullAllT0 = nullF;  nullAllLate = nullF;
            tails = find(lab > 0);  strata = stimTr(tails);
            for p = 1:N_PERM
                lp = lab;  lp(tails) = permute_within(lab(tails), strata);
                Q = summ(core(lp, one), ones(numel(us), 1));
                nullF(p) = Q.dMean;  nullSl(p) = Q.dSlope;  nullD0(p, :) = Q.dT0;  nullLate(p, :) = Q.dLate;
                nullAllT0(p) = Q.dT0all;  nullAllLate(p) = Q.dLateAll;
            end
            % bootstrap: trials within stimulus x group, then sites
            bF = nan(N_BOOT, 1);  bSl = bF;  bT0 = nan(N_BOOT, N_DBINS, 2);  bLate = bT0;  bAllT0 = nan(N_BOOT, 2);
            bP = nan(nB, N_DBINS, 2, N_BOOT, 'single');
            sg = findgroups(stimTr, lab);
            for b = 1:N_BOOT
                wts = boot_weights(sg);
                pick = randi(nS, nS, 1);  cnt = accumarray(pick, 1, [nS 1]);
                Q = summ(core(lab, wts), cnt(us));
                bF(b) = Q.dMean;  bSl(b) = Q.dSlope;  bT0(b, :, :) = Q.t0;  bLate(b, :, :) = Q.late;  bAllT0(b, :) = Q.t0all;
                bP(:, :, :, b) = Q.P;
            end

            R = O;
            R.area = D.areaNames{ai};  R.nSites = nS;  R.nUnits = numel(us);  R.nUbin = nUbin;  R.gcBin = gcBin;  R.gcEdges = e;
            R.P_dMean = perm_p(O.dMean, nullF);  R.P_dSlope = perm_p(O.dSlope, nullSl);
            R.P_dT0 = arrayfun(@(j) perm_p(O.dT0(j), nullD0(:, j)), 1:N_DBINS);
            R.P_dLate = arrayfun(@(j) perm_p(O.dLate(j), nullLate(:, j)), 1:N_DBINS);
            R.P_dT0all = perm_p(O.dT0all, nullAllT0);  R.P_dLateAll = perm_p(O.dLateAll, nullAllLate);
            R.nullMean = struct('dMean', mean(nullF), 'dSlope', mean(nullSl), 'dT0all', mean(nullAllT0), 'dLateAll', mean(nullAllLate));
            R.CI_dMean = prctile(bF, [2.5 97.5]);  R.CI_dSlope = prctile(bSl, [2.5 97.5]);
            R.CI_t0 = prctile(bT0, [2.5 97.5]);  R.CI_late = prctile(bLate, [2.5 97.5]);
            R.CI_dT0all = prctile(bAllT0(:, 1) - bAllT0(:, 2), [2.5 97.5]);
            R.CI_P = cat(4, prctile(bP, 2.5, 4), prctile(bP, 97.5, 4));
            RES(ai).R = R;

            fprintf('[%s %s %s] %d sites, %d units; GC bins %s (units %s)\n', DS, VAR, R.area, nS, R.nUnits, ...
                mat2str(round(gcBin', 1)), mat2str(nUbin'));
            for j = 1:N_DBINS
                fprintf('   bin %d (GC %.1f): t0 fast %.0f [%.0f %.0f] slow %.0f [%.0f %.0f]  dt0 %+.0f P=%.3f | late fast %.3f slow %.3f P=%.3f\n', ...
                    j, gcBin(j), O.t0(j, 1), R.CI_t0(:, j, 1), O.t0(j, 2), R.CI_t0(:, j, 2), O.dT0(j), R.P_dT0(j), ...
                    O.late(j, 1), O.late(j, 2), R.P_dLate(j));
            end
            fprintf('   slope (ms/GC) fast %.1f slow %.1f: d %+.1f [%+.1f %+.1f] P=%.3f | mean onset shift %+.0f ms [%+.0f %+.0f] P=%.3f\n', ...
                O.slope(1), O.slope(2), O.dSlope, R.CI_dSlope, R.P_dSlope, O.dMean, R.CI_dMean, R.P_dMean);
            fprintf('   all units: t0 fast-slow %+.0f [%+.0f %+.0f] P=%.3f; late fast-slow %+.3f P=%.3f (null means %+.1f ms, %+.4f)\n', ...
                O.dT0all, R.CI_dT0all, R.P_dT0all, O.dLateAll, R.P_dLateAll, R.nullMean.dT0all, R.nullMean.dLateAll);
        end
        save(fullfile(outDir, sprintf('rtm_%s_%s.mat', DS, VAR)), 'RES', 'tC', 'lab', 'rt', 'comp', 'DS', 'VAR', ...
            'FIT_WIN', 'LATE_WIN', 'N_BOOT', 'N_PERM', 'N_DBINS', 'ANT_MS');
        rtm_figure(outDir, DS, VAR);
    end
    clear D X
end

%% ===================================================================================
function S = summarise(U, w, uBin, nBins, gcBin, tC, fitWin, lateWin)
% Bin x group traces (weighted unit means), onset fits, slopes, late window.
nB = size(U, 2);  P = nan(nB, nBins, 2);
for j = 1:nBins
    ii = uBin == j & w > 0;
    for g = 1:2
        x = U(ii, :, g);  ww = w(ii);
        P(:, j, g) = (sum(x .* ww, 1, 'omitnan') ./ sum(isfinite(x) .* ww, 1))';
    end
end
F = fit_shared(reshape(P, nB, []), tC, fitWin);
S.t0 = reshape(F.t0, nBins, 2);  S.P = P;
late = tC >= lateWin(1) & tC < lateWin(2);
S.late = squeeze(mean(P(late, :, :), 1));
S.slope = [0 0];
for g = 1:2, c = polyfit(gcBin, S.t0(:, g), 1);  S.slope(g) = c(1); end
S.dSlope = S.slope(1) - S.slope(2);  S.dT0 = S.t0(:, 1) - S.t0(:, 2);  S.dMean = mean(S.dT0);
S.dLate = S.late(:, 1) - S.late(:, 2);
% all units pooled (same unit set, same weights)
Pall = nan(nB, 2);
for g = 1:2
    x = U(w > 0, :, g);  ww = w(w > 0);
    Pall(:, g) = (sum(x .* ww, 1, 'omitnan') ./ sum(isfinite(x) .* ww, 1))';
end
Fa = fit_shared(Pall, tC, fitWin);
S.Pall = Pall;  S.t0all = Fa.t0;  S.dT0all = Fa.t0(1) - Fa.t0(2);
S.dLateAll = mean(Pall(late, 1)) - mean(Pall(late, 2));
end

function Ut = unit_traces(X2, valid, nS, nB, labels, wts, stimTr, img, role, nStim, us, uq, uSign)
% Unit (site, image) T-D traces for groups 1 and 2: stimulus means from the
% group's trials (weights wts), each stimulus weighted equally within a role.
nImg = max(img);  nU = numel(us);  Ut = nan(nU, nB, 2);
for g = 1:2
    inG = labels == g & wts > 0;
    Z = sparse(find(inG), stimTr(inG), wts(inG), numel(labels), nStim);
    M = (X2 * Z) ./ (valid * Z);  M(~isfinite(M)) = NaN;       % (site,bin) x stim
    has = full(any(Z, 1))';
    Wp = sparse(1:nStim, img, double(role > 0 & has), nStim, nImg);
    Wm = sparse(1:nStim, img, double(role < 0 & has), nStim, nImg);
    Wp = Wp ./ max(sum(Wp, 1), 1);  Wm = Wm ./ max(sum(Wm, 1), 1);
    okP = full(sum(Wp, 1) > 0);  okM = full(sum(Wm, 1) > 0);
    M0 = M;  M0(isnan(M0)) = 0;                               % NaN only from session exclusions
    Dimg = M0 * Wp - M0 * Wm;                                  % (site,bin) x image
    Dimg(:, ~(okP & okM)) = NaN;
    Dimg = reshape(Dimg, nS, nB, nImg);
    Dflat = reshape(permute(Dimg, [1 3 2]), nS * nImg, nB);
    Ut(:, :, g) = Dflat(us + (uq - 1) * nS, :) .* uSign;
end
end

function [X2, V2] = prep(X)
[nU, ~, nB] = size(X);
X2 = double(reshape(permute(X, [1 3 2]), nU * nB, []));
V2 = double(~isnan(X2));  X2(isnan(X2)) = 0;
end

function F = fit_shared(P, tC, win)
ii = tC >= win(1) & tC <= win(2);  t = tC(ii);  Y = movmean(P(ii, :), 3);  nG = size(Y, 2);
p0 = [zeros(1, nG), max(max(Y, [], 1) - min(Y, [], 1), 1e-3), repmat(200, 1, nG), 40];
lb = [-inf(1, nG), zeros(1, nG), repmat(win(1), 1, nG), 5];
ub = [ inf(1, nG), inf(1, nG), repmat(win(2), 1, nG), 150];
mdl = @(p, t) p(1:nG) + p(nG+1:2*nG) ./ (1 + exp(-(t - p(2*nG+1:3*nG)) / p(end)));
opt = optimoptions('lsqcurvefit', 'Display', 'off', 'MaxFunctionEvaluations', 6000);
p = lsqcurvefit(mdl, p0, t, Y, lb, ub, opt);
F.t0 = p(2*nG+1:3*nG);  F.A = p(nG+1:2*nG);  F.tau = p(end);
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

function rtm_figure(outDir, DS, VAR)
R0 = load(fullfile(outDir, sprintf('rtm_%s_%s.mat', DS, VAR)));
cF = [0.922 0.408 0.204];  cS = [0.063 0.259 0.506];  ink = [0.32 0.32 0.31];  grid = [0.85 0.85 0.85];
nb = R0.N_DBINS;  t = R0.tC;  k = t > -100;
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 32 20], 'Visible', 'off');
tl = tiledlayout(fig, 3, nb + 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf(['Nilson %s, %s trials: fastest vs slowest 25%% of RT within each stimulus (fast n=%d, median %.0f ms, %.0f%% antic.; ' ...
    'slow n=%d, median %.0f ms) - matched units, binned by distance from the junction'], DS, VAR, R0.comp(1).n, R0.comp(1).medRT, ...
    100 * R0.comp(1).pAnt, R0.comp(2).n, R0.comp(2).medRT), 'FontSize', 9);
for ai = 1:3
    R = R0.RES(ai).R;
    for j = 1:nb
        ax = nexttile(tl);  hold(ax, 'on');  yline(ax, 0, 'Color', grid, 'HandleVisibility', 'off');
        for g = 1:2
            if g == 1, c = cF; nm = 'fastest 25%'; else, c = cS; nm = 'slowest 25%'; end
            fill(ax, [t(k); flipud(t(k))], [movmean(R.CI_P(k, j, g, 1), 3); flipud(movmean(R.CI_P(k, j, g, 2), 3))], c, ...
                'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
            plot(ax, t(k), movmean(R.P(k, j, g), 3), 'Color', c, 'LineWidth', 1.5, 'DisplayName', nm);
        end
        xlim(ax, [-100 500]);  xlabel(ax, 'time re stim (ms)');
        if j == 1, ylabel(ax, sprintf('%s  T-D (norm.)', R.area)); end
        if ai == 1 && j == 1, legend(ax, 'Box', 'off', 'Location', 'northwest', 'FontSize', 7); end
        title(ax, {sprintf('%s, GC %.1f-%.1f (%d units)', R.area, R.gcEdges(j), min(R.gcEdges(j + 1), max(R.gcBin) * 1.5), R.nUbin(j)), ...
            sprintf('\\Deltat0 %+.0f ms P=%.2f; late P=%.2f', R.dT0(j), R.P_dT0(j), R.P_dLate(j))}, 'FontWeight', 'normal', 'FontSize', 7);
        set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'XColor', ink, 'YColor', ink);
    end
    % onset vs distance
    ax = nexttile(tl);  hold(ax, 'on');
    for g = 1:2
        if g == 1, c = cF; else, c = cS; end
        lo = R.t0(:, g) - R.CI_t0(1, :, g)';  hi = R.CI_t0(2, :, g)' - R.t0(:, g);
        errorbar(ax, R.gcBin + (g - 1.5) * 0.15, R.t0(:, g), lo, hi, 'o', 'Color', c, 'MarkerFaceColor', c, 'MarkerSize', 4, ...
            'CapSize', 0, 'LineWidth', 1);
        cc = polyfit(R.gcBin, R.t0(:, g), 1);  xx = linspace(min(R.gcBin) - 0.5, max(R.gcBin) + 0.5, 10);
        plot(ax, xx, polyval(cc, xx), '-', 'Color', [c 0.6], 'LineWidth', 1);
    end
    xlabel(ax, 'distance from junction (object widths)');  ylabel(ax, 'onset t0 (ms)');
    title(ax, {sprintf('slope fast %.1f vs slow %.1f ms/GC, P=%.2f', R.slope(1), R.slope(2), R.P_dSlope), ...
        sprintf('mean shift %+.0f ms, P=%.2f', R.dMean, R.P_dMean)}, 'FontWeight', 'normal', 'FontSize', 7);
    set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'XColor', ink, 'YColor', ink);
    % late amplitude vs distance
    ax = nexttile(tl);  hold(ax, 'on');
    for g = 1:2
        if g == 1, c = cF; else, c = cS; end
        lo = R.late(:, g) - R.CI_late(1, :, g)';  hi = R.CI_late(2, :, g)' - R.late(:, g);
        errorbar(ax, R.gcBin + (g - 1.5) * 0.15, R.late(:, g), lo, hi, 'o-', 'Color', c, 'MarkerFaceColor', c, 'MarkerSize', 4, ...
            'CapSize', 0, 'LineWidth', 1);
    end
    xlabel(ax, 'distance from junction (object widths)');  ylabel(ax, sprintf('T-D %d-%d ms', R0.LATE_WIN));
    title(ax, sprintf('all units: late fast-slow %+.3f, P=%.2f', R.dLateAll, R.P_dLateAll), 'FontWeight', 'normal', 'FontSize', 7);
    set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'XColor', ink, 'YColor', ink);
end
fo = fullfile(outDir, sprintf('rtm_fig_%s_%s', DS, VAR));
exportgraphics(fig, [fo '.png'], 'Resolution', 200);
print(fig, [fo '.pdf'], '-dpdf', '-vector', '-bestfit');
fprintf('Saved %s.pdf/.png\n', fo);
end
