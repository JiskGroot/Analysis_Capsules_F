% rt_q25.m
% Fastest 25% vs slowest 25% of saccadic RT, Nilson. Set DATASET = 'lines' /
% 'thick2' (default: both). All correct trials, anticipatory saccades included.
%
% RT = saccade bit re go cue. Split on residual RT (additive block + stimulus
% effects removed, so saccade geometry and session drift do not define the
% groups); the composition of each tail (raw RT, % anticipatory) is reported.
% T-D per site x image as in rt_compute (role means, colour-balanced, per-trial
% baseline, per-site day-centring); population trace = mean over sites.
% Onset t0: shared-slope logistic (0-500 ms). CIs: hierarchical bootstrap
% (trials within block x stimulus, then sites). P: labels permuted within
% block x stimulus; time-resolved fast-slow difference with a familywise
% (max over 0-500 ms) threshold.
%
% Output: results_thick/saccade_rt/rt_q25_<DATASET>.mat, rt_q25_fig.pdf/.png

if ~exist('DATASET', 'var'), DATASETS = {'lines', 'thick2'}; else, DATASETS = {DATASET}; end
if exist('FIG_ONLY', 'var') && FIG_ONLY, DATASETS = {}; end    % redraw the figure from saved results
if ~exist('N_BOOT', 'var'), N_BOOT = 500; end
if ~exist('N_PERM', 'var'), N_PERM = 1000; end
FIT_WIN = [0 500];  LATE_WIN = [300 500];  EARLY_WIN = [150 250];  ANT_MS = 100;  SNR_THR = 0.7;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'joint_analyses'));
outDir = fullfile(here, '..', '..', '..', '..', 'results_thick', 'saccade_rt');
St = load(fullfile(outDir, 'sacc_times_N.mat'), 'S');

for dsi = 1:numel(DATASETS)
    DS = DATASETS{dsi};  rng(21);
    D = jl_load('N', DS);
    A = D.A;  tC = D.tC;  nB = D.nB;  nTr = numel(D.trRows);
    stimTr = D.stimTr;  dayTr = D.dayTr;  blkTr = dayTr * 10 + A(D.trRows, 10);
    rt = St.S.(DS).rt_go_ms(D.trRows);
    assert(all(St.S.(DS).correct(D.trRows) == 1));

    % preprocessing
    X = D.X - mean(D.X(:, :, tC < 0), 3, 'omitnan');
    for d = unique(dayTr)'
        ii = dayTr == d;  X(:, ii, :) = X(:, ii, :) - mean(X(:, ii, :), 2, 'omitnan');
    end
    EX = site_session_exclusions("N");
    for i = 1:height(EX), X(EX.siteGlobal(i), dayTr == EX.day(i), :) = NaN; end

    % residual RT and tails
    [~, ~, gb] = unique(blkTr);  [~, ~, gs] = unique(stimTr);
    r = rt - mean(rt);
    for it = 1:50
        mb = accumarray(gb, r, [], @mean);  r = r - mb(gb);
        ms = accumarray(gs, r, [], @mean);  r = r - ms(gs);
    end
    lab = zeros(nTr, 1);
    lab(r <= prctile(r, 25)) = 1;                  % fastest 25%
    lab(r >= prctile(r, 75)) = 2;                  % slowest 25%
    comp = struct();
    for g = 1:2
        comp(g).n = sum(lab == g);  comp(g).medRT = median(rt(lab == g));
        comp(g).iqrRT = prctile(rt(lab == g), [25 75]);  comp(g).pAnt = mean(rt(lab == g) < ANT_MS);
    end
    fprintf('[%s] fast 25%%: n=%d, median RT %.0f ms (IQR %.0f-%.0f), %.0f%% anticipatory | slow 25%%: n=%d, median %.0f ms (IQR %.0f-%.0f), %.0f%% anticipatory\n', ...
        DS, comp(1).n, comp(1).medRT, comp(1).iqrRT, 100 * comp(1).pAnt, comp(2).n, comp(2).medRT, comp(2).iqrRT, 100 * comp(2).pAnt);

    % behaviour: accuracy in the raw-RT tails of all trials (incl. errors)
    rtAll = St.S.(DS).rt_go_ms;  cAll = St.S.(DS).correct == 1;
    beh = struct('rtAll', rtAll, 'correct', cAll, 'accFast', mean(cAll(rtAll <= prctile(rtAll, 25))), ...
        'accSlow', mean(cAll(rtAll >= prctile(rtAll, 75))));
    fprintf('[%s] accuracy, raw-RT tails of all trials: fastest 25%% %.3f, slowest 25%% %.3f\n', DS, beh.accFast, beh.accSlow);

    strata = findgroups(blkTr, stimTr);
    inWin = @(w) tC >= w(1) & tC < w(2);
    post = tC > 0 & tC < 500;
    RES = struct();
    for ai = 1:3
        U = find(D.chArea == ai & D.SNRch > SNR_THR & any(D.aSite ~= 0, 2));  nU = numel(U);
        [X2, V2] = prep(X(U, :, :));
        trace = @(labels, wts) site_traces(X2, V2, nU, nB, labels, wts, stimTr, D.img, D.role, D.aSite(U, :), D.nStim, 2);
        one = ones(nTr, 1);
        Dobs = trace(lab, one);  P = squeeze(mean(Dobs, 1, 'omitnan'));
        F = fit_shared(P, tC, FIT_WIN);
        dObs = P(:, 1) - P(:, 2);

        bP = nan(nB, 2, N_BOOT);  bt0 = nan(N_BOOT, 2);
        for b = 1:N_BOOT
            Db = trace(lab, boot_weights(strata));
            Pb = squeeze(mean(Db(randi(nU, nU, 1), :, :), 1, 'omitnan'));
            bP(:, :, b) = Pb;  Fb = fit_shared(Pb, tC, FIT_WIN);  bt0(b, :) = Fb.t0;
        end
        pD = nan(nB, N_PERM);  pt0 = nan(N_PERM, 1);
        for p = 1:N_PERM
            Pp = squeeze(mean(trace(permute_within(lab, strata), one), 1, 'omitnan'));
            pD(:, p) = Pp(:, 1) - Pp(:, 2);  Fp = fit_shared(Pp, tC, FIT_WIN);  pt0(p) = Fp.t0(1) - Fp.t0(2);
        end
        thr = prctile(max(abs(pD(post, :) - mean(pD(post, :), 2)), [], 1), 95);
        sig = post & abs(dObs - mean(pD, 2)) > thr;

        w = struct();
        for wn = {'early', 'late'}
            if strcmp(wn{1}, 'early'), ii = inWin(EARLY_WIN); else, ii = inWin(LATE_WIN); end
            m = mean(P(ii, :), 1);  mb = squeeze(mean(bP(ii, :, :), 1));  nd = mean(pD(ii, :), 1);
            w.(wn{1}) = struct('fast', m(1), 'slow', m(2), 'fastCI', prctile(mb(1, :), [2.5 97.5]), ...
                'slowCI', prctile(mb(2, :), [2.5 97.5]), 'diff', m(1) - m(2), 'diffCI', prctile(mb(1, :) - mb(2, :), [2.5 97.5]), ...
                'P', perm_p(m(1) - m(2), nd));
        end
        RES(ai).area = D.areaNames{ai};  RES(ai).nSites = nU;  RES(ai).P = P;  RES(ai).fit = F;
        RES(ai).PCI = cat(3, prctile(bP, 2.5, 3), prctile(bP, 97.5, 3));
        RES(ai).dObs = dObs;  RES(ai).dThr = thr;  RES(ai).dNullMean = mean(pD, 2);  RES(ai).sig = sig;
        RES(ai).dt0 = F.t0(1) - F.t0(2);  RES(ai).dt0CI = prctile(bt0(:, 1) - bt0(:, 2), [2.5 97.5]);
        RES(ai).dt0P = perm_p(F.t0(1) - F.t0(2), pt0);  RES(ai).t0CI = prctile(bt0, [2.5 97.5]);  RES(ai).win = w;

        fprintf('[%s %s] %d sites | t0 fast %.0f [%.0f %.0f], slow %.0f [%.0f %.0f]; fast-slow %+.0f ms [%+.0f %+.0f] P=%.3f\n', ...
            DS, D.areaNames{ai}, nU, F.t0(1), RES(ai).t0CI(:, 1), F.t0(2), RES(ai).t0CI(:, 2), RES(ai).dt0, RES(ai).dt0CI, RES(ai).dt0P);
        for wn = {'early', 'late'}
            x = w.(wn{1});
            fprintf('   %-5s fast %.3f | slow %.3f | diff %+.3f [%+.3f %+.3f] P=%.3f\n', wn{1}, x.fast, x.slow, x.diff, x.diffCI, x.P);
        end
        fprintf('   FWE-sig fast-slow bins: %s\n', mat2str(round(tC(sig))'));
    end
    save(fullfile(outDir, sprintf('rt_q25_%s.mat', DS)), 'RES', 'tC', 'lab', 'rt', 'r', 'comp', 'beh', ...
        'FIT_WIN', 'LATE_WIN', 'EARLY_WIN', 'N_BOOT', 'N_PERM', 'SNR_THR', 'ANT_MS');
    clear D X X2 V2
end
rt_q25_figure(outDir);

%% ===================================================================================
function rt_q25_figure(outDir)
cF = [0.922 0.408 0.204];  cS = [0.063 0.259 0.506];   % fastest 25% orange, slowest 25% dark blue
ink = [0.32 0.32 0.31];  grid = [0.85 0.85 0.85];
DSS = {'lines', 'thick2'};
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 30 24], 'Visible', 'off');
tl = tiledlayout(fig, 4, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, 'Nilson: fastest 25% vs slowest 25% of saccadic RT (residual RT; anticipatory saccades included)', 'FontSize', 10);
for di = 1:2
    R = load(fullfile(outDir, sprintf('rt_q25_%s.mat', DSS{di})));
    t = R.tC;  k = t > -100;
    % RT histogram with tails
    ax = nexttile(tl, (di - 1) * 2 + 1, [1 2]);  hold(ax, 'on');
    e = 0:10:450;
    histogram(ax, R.rt(R.lab == 0), e, 'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'w', 'DisplayName', 'middle 50%');
    histogram(ax, R.rt(R.lab == 1), e, 'FaceColor', cF, 'EdgeColor', 'w', 'FaceAlpha', 0.8, 'DisplayName', ...
        sprintf('fastest 25%% (median %.0f ms, %.0f%% antic.)', R.comp(1).medRT, 100 * R.comp(1).pAnt));
    histogram(ax, R.rt(R.lab == 2), e, 'FaceColor', cS, 'EdgeColor', 'w', 'FaceAlpha', 0.8, 'DisplayName', ...
        sprintf('slowest 25%% (median %.0f ms)', R.comp(2).medRT));
    xlabel(ax, 'RT re go cue (ms)');  ylabel(ax, 'correct trials');
    legend(ax, 'Box', 'off', 'FontSize', 7);
    title(ax, sprintf('%s: accuracy in raw-RT tails, fastest %.2f vs slowest %.2f', DSS{di}, R.beh.accFast, R.beh.accSlow), ...
        'FontWeight', 'normal', 'FontSize', 8);
    style(ax, ink);
end
for di = 1:2
    R = load(fullfile(outDir, sprintf('rt_q25_%s.mat', DSS{di})));
    t = R.tC;  k = t > -100;
    for ai = 1:3
        E = R.RES(ai);
        ax = nexttile(tl);  hold(ax, 'on');
        yline(ax, 0, 'Color', grid, 'HandleVisibility', 'off');
        for g = 1:2
            if g == 1, c = cF; nm = 'fastest 25%'; else, c = cS; nm = 'slowest 25%'; end
            fill(ax, [t(k); flipud(t(k))], [movmean(E.PCI(k, g, 1), 3); flipud(movmean(E.PCI(k, g, 2), 3))], c, ...
                'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
            plot(ax, t(k), movmean(E.P(k, g), 3), 'Color', c, 'LineWidth', 1.5, 'DisplayName', nm);
        end
        yl = ylim(ax);  s = E.sig & k;
        plot(ax, t(s), repmat(yl(1) + 0.04 * diff(yl), sum(s), 1), 's', 'Color', ink, 'MarkerFaceColor', ink, ...
            'MarkerSize', 2.5, 'HandleVisibility', 'off');
        xlim(ax, [-100 500]);  xlabel(ax, 'time re stim (ms)');
        if ai == 1, ylabel(ax, sprintf('%s  T-D (norm.)', DSS{di})); end
        if ai == 1 && di == 1, legend(ax, 'Box', 'off', 'Location', 'northwest', 'FontSize', 7); end
        title(ax, {sprintf('%s (%d sites)', E.area, E.nSites), sprintf('onset fast-slow %+.0f ms, P=%.2f; late P=%.3f', ...
            E.dt0, E.dt0P, E.win.late.P)}, 'FontWeight', 'normal', 'FontSize', 7);
        style(ax, ink);
    end
    % window summary: fast - slow difference corrected for trial composition
    % (minus the mean of the within-block x stimulus label-permutation null)
    ax = nexttile(tl);  hold(ax, 'on');
    yline(ax, 0, 'Color', grid);
    for ai = 1:3
        E = R.RES(ai);
        for wi = 1:2
            if wi == 1, x = E.win.early; ii = t >= R.EARLY_WIN(1) & t < R.EARLY_WIN(2); c = [0.6 0.6 0.6];
            else,       x = E.win.late;  ii = t >= R.LATE_WIN(1) & t < R.LATE_WIN(2);   c = ink; end
            nm = mean(E.dNullMean(ii));  y = x.diff - nm;  ci = x.diffCI - nm;
            xx = ai + (wi - 1.5) * 0.25;
            errorbar(ax, xx, y, y - ci(1), ci(2) - y, 'o', 'Color', c, 'MarkerFaceColor', c, 'MarkerSize', 4, 'CapSize', 0, 'LineWidth', 1);
            text(ax, xx, ci(2), sprintf('%.2f', x.P), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                'FontSize', 6, 'Color', ink);
        end
    end
    set(ax, 'XTick', 1:3, 'XTickLabel', {'V1', 'V4', 'IT'});  xlim(ax, [0.5 3.5]);
    ylabel(ax, 'fast - slow T-D, composition-corrected');
    title(ax, {sprintf('grey %d-%d ms, black %d-%d ms', R.EARLY_WIN, R.LATE_WIN), 'labels: permutation P'}, ...
        'FontWeight', 'normal', 'FontSize', 7);
    style(ax, ink);
end
fo = fullfile(outDir, 'rt_q25_fig');
exportgraphics(fig, [fo '.png'], 'Resolution', 200);
print(fig, [fo '.pdf'], '-dpdf', '-vector', '-bestfit');
fprintf('Saved %s.pdf/.png\n', fo);
end

function style(ax, ink)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'FontName', 'Arial', 'XColor', ink, 'YColor', ink);
end

function [X2, V2] = prep(X)
[nU, ~, nB] = size(X);
X2 = double(reshape(permute(X, [1 3 2]), nU * nB, []));
V2 = double(~isnan(X2));  X2(isnan(X2)) = 0;
end

function D = site_traces(X2, valid, nU, nB, labels, wts, stimTr, img, role, aSite, nStim, nG)
% Site x bin x group T-D (groups = labels 1..nG); wts = trial weights.
nImg = size(aSite, 2);  D = nan(nU, nB, nG);
for g = 1:nG
    inG = labels == g & wts > 0;
    cnt = accumarray(stimTr(inG), 1, [nStim 1]);
    Z = sparse(find(inG), stimTr(inG), wts(inG), numel(labels), nStim);
    M = (X2 * Z) ./ (valid * Z);  M(isinf(M)) = NaN;
    M = reshape(M, nU, nB, nStim);  has = cnt > 0;
    Dimg = nan(nU, nB, nImg);
    for q = 1:nImg
        kp = find(img == q & role > 0 & has);  km = find(img == q & role < 0 & has);
        if isempty(kp) || isempty(km), continue; end
        Dimg(:, :, q) = mean(M(:, :, kp), 3, 'omitnan') - mean(M(:, :, km), 3, 'omitnan');
    end
    Dimg = Dimg .* reshape(aSite, nU, 1, nImg);
    Dimg(repmat(reshape(aSite == 0, nU, 1, nImg), 1, nB, 1)) = NaN;
    D(:, :, g) = mean(Dimg, 3, 'omitnan');
end
end

function F = fit_shared(P, tC, win)
ii = tC >= win(1) & tC <= win(2);  t = tC(ii);  Y = P(ii, :);  nG = size(Y, 2);
p0 = [zeros(1, nG), max(max(Y, [], 1) - min(Y, [], 1), 1e-3), repmat(200, 1, nG), 40];
lb = [-inf(1, nG), zeros(1, nG), repmat(win(1), 1, nG), 5];
ub = [ inf(1, nG), inf(1, nG), repmat(win(2), 1, nG), 150];
mdl = @(p, t) p(1:nG) + p(nG+1:2*nG) ./ (1 + exp(-(t - p(2*nG+1:3*nG)) / p(end)));
opt = optimoptions('lsqcurvefit', 'Display', 'off', 'MaxFunctionEvaluations', 4000);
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
