% dist_compute.m
% Joint distance model for the onset of attentional modulation: is the T-D
% onset set by the distance from the junction in pixels or in object widths
% (growth-cone units)? Lines (one width per array, distance varies widely) and
% thick2 (width varies at matched pixel distance) are fitted together.
% Set M = 'N'/'F'.
%
% Unit = (site, image), RF on one arm of the image; unit trace = signed T-D
% (target-role minus distractor-role stimulus means, correct trials, per-trial
% baseline, per-site day-centring). Units are binned by distance d (px) within
% each width group (lines: each array width; thick2: thin/medium/thick tier),
% N_DBINS equal-count bins. Bin trace = mean of its units; onset t0 from a
% shared-slope logistic per dataset x area (0-500 ms).
%
% Model per area:  t0 = a_dataset + b * d * (W_REF / w)^gamma
%   gamma = 0 : latency follows pixel distance
%   gamma = 1 : latency follows distance in object widths (GC units)
% Weighted least squares (weights 1/var of t0 from the site bootstrap);
% gamma by profile over a grid. Site bootstrap -> CIs on gamma, b, and the
% AIC difference between the gamma = 0 and gamma = 1 models.
%
% Output: results_thick/joint_analyses/dist_results_<M>.mat

if ~exist('M', 'var'), M = 'N'; end
if ~exist('N_BOOT', 'var'), N_BOOT = 300; end
N_DBINS  = 3;
W_REF    = 40;
FIT_WIN  = [0 500];
GAMMAS   = -1:0.05:2.5;
MIN_UNITS = 20;
rng(5);

DSS = {'lines', 'thick2'};
U = struct();                                     % unit-level traces per dataset
for di = 1:2
    D = jl_load(M, DSS{di});
    thr = jl_snr_thr(M, DSS{di});
    X = D.X - mean(D.X(:, :, D.tC < 0), 3, 'omitnan');
    for d = unique(D.dayTr)'
        ii = D.dayTr == d;  X(:, ii, :) = X(:, ii, :) - mean(X(:, ii, :), 2, 'omitnan');
    end
    if M == 'N'
        EX = site_session_exclusions("N");
        for i = 1:height(EX), X(EX.siteGlobal(i), D.dayTr == EX.day(i), :) = NaN; end
    end
    % stimulus means -> image T-D per site
    Mk = nan(size(X, 1), D.nB, D.nStim);
    for k = 1:D.nStim, Mk(:, :, k) = mean(X(:, D.stimTr == k, :), 2, 'omitnan'); end
    if strcmp(DSS{di}, 'thick2')
        uw = unique(D.wImg);  grpImg = ceil(3 * arrayfun(@(w) find(uw == w), D.wImg) / numel(uw));
    else
        [~, ~, grpImg] = unique(round(D.wImg, 1));
    end
    for ai = 1:3
        sites = find(D.chArea == ai & D.SNRch > thr & any(D.aSite ~= 0, 2));
        [ss, qq] = find(D.aSite(sites, :) ~= 0);
        n = numel(ss);  T = nan(n, D.nB);
        for i = 1:n
            u = sites(ss(i));  q = qq(i);
            kp = D.img == q & D.role > 0;  km = D.img == q & D.role < 0;
            T(i, :) = D.aSite(u, q) * (mean(Mk(u, :, kp), 3, 'omitnan') - mean(Mk(u, :, km), 3, 'omitnan'));
        end
        U(di, ai).trace = T;  U(di, ai).site = sites(ss);
        U(di, ai).dpx = D.dpx(sub2ind(size(D.dpx), sites(ss), qq));
        U(di, ai).w = D.wImg(qq);  U(di, ai).grp = grpImg(qq);
    end
    tC = D.tC;  areaNames = D.areaNames;  outDir = D.outDir;
    clear D X Mk
end

%% bins (fixed on the observed units)
for di = 1:2
    for ai = 1:3
        u = U(di, ai);  bin = zeros(numel(u.dpx), 1);  nb = 0;
        for g = unique(u.grp)'
            ii = find(u.grp == g & isfinite(u.dpx));
            if numel(ii) < MIN_UNITS * 2, continue; end
            nbg = min(N_DBINS, floor(numel(ii) / MIN_UNITS));
            e = prctile(u.dpx(ii), linspace(0, 100, nbg + 1));  e(end) = inf;
            b = discretize(u.dpx(ii), e);
            bin(ii) = nb + b;  nb = nb + nbg;
        end
        U(di, ai).bin = bin;  U(di, ai).nBins = nb;
    end
end

%% observed fits and site bootstrap
RES = struct();
for ai = 1:3
    obs = bin_table(U(:, ai), tC, FIT_WIN, []);
    bootT0 = nan(height(obs), N_BOOT);
    for b = 1:N_BOOT
        r = bin_table(U(:, ai), tC, FIT_WIN, 'boot');
        bootT0(:, b) = r.t0;
    end
    obs.t0se = std(bootT0, 0, 2, 'omitnan');
    good = isfinite(obs.t0) & obs.t0se > 0 & obs.nUnits >= MIN_UNITS;

    fitObs = gamma_fit(obs(good, :), obs.t0(good), obs.t0se(good), GAMMAS, W_REF);
    bootG = nan(N_BOOT, 1);  bootB = nan(N_BOOT, 1);  bootDAIC = nan(N_BOOT, 1);
    for b = 1:N_BOOT
        ok = good & isfinite(bootT0(:, b));
        fb = gamma_fit(obs(ok, :), bootT0(ok, b), obs.t0se(ok), GAMMAS, W_REF);
        bootG(b) = fb.gamma;  bootB(b) = fb.b;  bootDAIC(b) = fb.aicPx - fb.aicGC;
    end
    RES(ai).area = areaNames{ai};  RES(ai).bins = obs;  RES(ai).good = good;  RES(ai).bootT0 = bootT0;
    RES(ai).fit = fitObs;  RES(ai).gammaCI = prctile(bootG, [2.5 97.5]);  RES(ai).bCI = prctile(bootB, [2.5 97.5]);
    RES(ai).dAIC_CI = prctile(bootDAIC, [2.5 97.5]);  RES(ai).bootG = bootG;
    RES(ai).pGammaLE0 = mean(bootG <= 0);  RES(ai).pGammaGE1 = mean(bootG >= 1);

    fprintf('\n[%s %s] %d bins (lines %d, thick2 %d)\n', M, areaNames{ai}, sum(good), ...
        sum(good & obs.ds == 1), sum(good & obs.ds == 2));
    fprintf('  gamma = %.2f [%.2f %.2f]  (boot P(gamma<=0) %.3f, P(gamma>=1) %.3f)\n', fitObs.gamma, ...
        RES(ai).gammaCI, RES(ai).pGammaLE0, RES(ai).pGammaGE1);
    fprintf('  slope b = %.3f ms/px-equivalent [%.3f %.3f]\n', fitObs.b, RES(ai).bCI);
    fprintf('  AIC px %.1f | GC %.1f | free gamma %.1f ; AIC(px)-AIC(GC) = %.1f [%.1f %.1f]\n', fitObs.aicPx, ...
        fitObs.aicGC, fitObs.aicFree, fitObs.aicPx - fitObs.aicGC, RES(ai).dAIC_CI);
    fprintf('  lines-only slope: %.3f ms/px ; thick2 thin-thick t0 at matched px: see figure\n', fitObs.bLinesOnly);
end

save(fullfile(outDir, sprintf('dist_results_%s.mat', M)), 'RES', 'U', 'tC', 'M', 'GAMMAS', ...
    'W_REF', 'N_DBINS', 'FIT_WIN', 'N_BOOT', 'areaNames', '-v7.3');
fprintf('Saved dist_results_%s.mat\n', M);

%% ===================================================================================
function T = bin_table(Ua, tC, win, mode)
% One row per (dataset, bin): mean trace, distance, width, onset fit.
rows = {};
for di = 1:numel(Ua)
    u = Ua(di);
    sites = unique(u.site);
    if strcmp(mode, 'boot')
        pick = sites(randi(numel(sites), numel(sites), 1));
        [~, loc] = ismember(pick, sites);
        cnt = accumarray(loc, 1, [numel(sites) 1]);
        [~, us] = ismember(u.site, sites);
        wt = cnt(us);
    else
        wt = ones(size(u.site));
    end
    P = nan(numel(tC), u.nBins);  dmean = nan(u.nBins, 1);  wmean = dmean;  gcm = dmean;  nU = dmean;  grp = dmean;
    for b = 1:u.nBins
        ii = u.bin == b & wt > 0;
        nU(b) = sum(u.bin == b);
        if ~any(ii), continue; end
        w = wt(ii);
        P(:, b) = sum(u.trace(ii, :) .* w, 1, 'omitnan')' ./ sum(~isnan(u.trace(ii, :)) .* w, 1)';
        dmean(b) = sum(u.dpx(ii) .* w) / sum(w);  wmean(b) = sum(u.w(ii) .* w) / sum(w);
        gcm(b) = sum(u.dpx(ii) ./ u.w(ii) .* w) / sum(w);  grp(b) = mode_val(u.grp(ii));
    end
    F = fit_shared(P, tC, win);
    rows{end+1} = table(repmat(di, u.nBins, 1), (1:u.nBins)', grp, nU, dmean, wmean, gcm, F.t0(:), F.A(:), ...
        'VariableNames', {'ds', 'bin', 'grp', 'nUnits', 'dpx', 'w', 'gc', 't0', 'A'}); %#ok<AGROW>
    if isempty(mode), rows{end}.P = P'; end
end
T = vertcat(rows{:});
end

function v = mode_val(x), v = mode(x); end

function F = fit_shared(P, tC, win)
ok = all(isfinite(P(tC >= win(1) & tC <= win(2), :)), 1);
F.t0 = nan(1, size(P, 2));  F.A = F.t0;
if sum(ok) < 1, return; end
ii = tC >= win(1) & tC <= win(2);  t = tC(ii);  Y = movmean(P(ii, ok), 3);  nG = size(Y, 2);
p0 = [zeros(1, nG), max(max(Y, [], 1) - min(Y, [], 1), 1e-3), repmat(200, 1, nG), 40];
lb = [-inf(1, nG), zeros(1, nG), repmat(win(1), 1, nG), 5];
ub = [ inf(1, nG), inf(1, nG), repmat(win(2), 1, nG), 150];
mdl = @(p, t) p(1:nG) + p(nG+1:2*nG) ./ (1 + exp(-(t - p(2*nG+1:3*nG)) / p(end)));
opt = optimoptions('lsqcurvefit', 'Display', 'off', 'MaxFunctionEvaluations', 20000);
p = lsqcurvefit(mdl, p0, t, Y, lb, ub, opt);
F.t0(ok) = p(2*nG+1:3*nG);  F.A(ok) = p(nG+1:2*nG);
% onsets of bins without a clear rise, or pinned at the window edge, are not interpretable
F.t0(ok & (F.A < 0.1 * max(F.A) | F.t0 <= win(1) + 5 | F.t0 >= win(2) - 5)) = NaN;   % no rise / pinned at a bound
end

function R = gamma_fit(T, t0, se, gammas, wref)
w = 1 ./ se.^2;  w = w / mean(w);
X0 = double([T.ds == 1, T.ds == 2]);
sse = nan(size(gammas));  bs = sse;
for i = 1:numel(gammas)
    d = T.dpx .* (wref ./ T.w).^gammas(i);
    Xg = [X0 d];  beta = lscov(Xg, t0, w);
    sse(i) = sum(w .* (t0 - Xg * beta).^2);  bs(i) = beta(3);
end
n = numel(t0);
aic = @(s, k) n * log(s / n) + 2 * k;
[~, ib] = min(sse);
R.gamma = gammas(ib);  R.b = bs(ib);  R.sseProfile = sse;
R.aicPx = aic(sse(gammas == 0), 3);  R.aicGC = aic(sse(abs(gammas - 1) < 1e-9), 3);  R.aicFree = aic(sse(ib), 4);
R.bPx = bs(gammas == 0);  R.bGC = bs(abs(gammas - 1) < 1e-9);
L = T.ds == 1;
if sum(L) > 2, bl = lscov([ones(sum(L), 1) T.dpx(L)], t0(L), w(L)); R.bLinesOnly = bl(2); else, R.bLinesOnly = NaN; end
end
