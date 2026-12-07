%% af_model.m
% Image-computable attention-field model for the animal datasets (2026-11-19).
%
% Question: does attentional labelling stay on the target object, or does it
% extend into the background (up to where the distractor is)?
%
% Data structure: observation = site x layout. A layout is one picture shown
% twice, with either animal as target (fg 2: P target, P on top; fg 1: S target).
% Per observation: late (200-500 ms) and early (40-100 ms) responses in both
% conditions, the RF (centre, radius; true frame) and both animal outlines.
%
% Model: the response difference P-target minus S-target is the RF-weighted
% difference of two attention fields (one per target assignment):
%   v = a * F_obj + b * F_bg + c * vE
%   F_obj = RF-weighted (in P - in S)                       object labels (overlap cancels)
%   F_bg  = RF-weighted background term of the model:
%     M1 object-bound : none (b = 0)
%     M2 gradient     : bg .* (exp(-dP/L) - exp(-dS/L))         L in deg
%     M3 reach        : bg .* ([dP <= R] - [dS <= R])            R in deg
%   b > 0: labelling spreads into the background; b < 0: suppressive surround.
%   vE (early-window difference) absorbs stimulus differences between the two
%   pictures (depth order at the overlap).
% Identity: "fill the background except within R of the distractor" and "spread
% R beyond the target" give the SAME difference ([dS > R] - [dP > R] = [dP <= R] -
% [dS <= R]), so T - D estimates the reach R but cannot say whether the
% distractor stops it. They differ in the common mode (T + D)/2: fill predicts
% more late activity far from both animals, reach predicts more near them
% (part B, background-only RFs; caveat: figure-ground background effects).
%
% RF: Gaussian, sd = radius / 2 (true-frame RF radius). Fields rasterised on a
% 4-px screen grid; RF weighting by Gaussian blur at 12 sd levels, sampled at
% the RF centre and interpolated in log sd.
% Fits: weighted LS (each site weight 1), per pool x area; leave-layouts-out
% 10-fold CV (R and L chosen inside the training folds); site bootstrap.
% Parameter recovery: data simulated from each model on the real design.
%
% Output: results/dataset_pooling/gap/af_model/ (af_obs.mat cache, af_results.mat,
% af_log.txt, af_summary.png, af_commonmode.png, af_recovery.png)
% Inputs (workspace, optional): REBUILD, NBOOT, NSIM

if ~exist('REBUILD', 'var'), REBUILD = false; end
if ~exist('NBOOT', 'var'), NBOOT = 200; end
if ~exist('NSIM', 'var'), NSIM = 20; end
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
CACHE = fullfile(OUT, 'sameobj', 'cache'); FIG = fullfile(OUT, 'gap', 'af_model');
if ~isfolder(FIG), mkdir(FIG); end
SNR_TH = struct('N', 0.7, 'F', 0.5);
POOL.grey = {'comp_nat', 'nat_9pos4'};
POOL.city = {'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'};
POOL.jungle = {'comp_back100_jungle', 'comp_half_jungle'};
PN = fieldnames(POOL); AREAS = {'V1', 'V4', 'IT'};
PPD.N = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'}, {25.86, 22.85, 25.86, 28.93, 22.85, 25.62});
PPD.F = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'}, {22.85, 22.85, 22.85, 22.85, 22.85, 25.62});
RG = [0.25 0.5 0.75 1 1.5 2 3 4 6 8 12];          % reach R (deg)
LG = [0.25 0.5 0.75 1 1.5 2 3 4 6 8 12];          % gradient length L (deg)
STP = 4; HX = 512; HY = 384; nx = 2 * HX / STP + 1; ny = 2 * HY / STP + 1;
SB = exp(linspace(log(0.75), log(40), 12));      % blur sd levels (grid units)
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
diary(fullfile(FIG, 'af_log.txt')); diary on
fprintf('\n==== af_model %s ====\n', datestr(now));
rng(3);

%% ================= A. features =================
fo = fullfile(FIG, 'af_obs.mat');
if isfile(fo) && ~REBUILD
    load(fo, 'T', 'FR', 'FL');
else
    nR = numel(RG); nL = numel(LG); K = 1 + nR + nL + 2;      % obj, reach, grad, bg, overlap
    T = cell(0, 1); FR = cell(0, 1); FL = cell(0, 1);
    for ip = 1:numel(PN)
        SETS = POOL.(PN{ip});
        for k = 1:numel(SETS)
            tag = SETS{k}; ds = regexprep(tag, '_jungle$', '');
            for M = 'NF'
                L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, tag)), 'Dk'); Dk = L_.Dk;
                R_ = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim'); st = R_.stim; TPL = Dk.TPL;
                s = Dk.site; ppd = PPD.(M)(ds);
                pass = s.snr >= SNR_TH.(M) & ~s.noisy & isfinite(s.c) & abs(real(s.c)) < HX & abs(imag(s.c)) < HY;
                keep = find(pass); z = s.c(keep); n = numel(keep); rw = s.row(keep);
                cx = (real(z) + HX) / STP + 1; cy = (HY - imag(z)) / STP + 1;
                sg = s.r(keep) / 2 / STP;                                   % RF sd (grid units)
                ls = log(min(max(sg, SB(1)), SB(end))); lSB = log(SB(:));
                bi = discretize(ls, lSB); bi(isnan(bi)) = numel(SB) - 1; bi = min(max(bi, 1), numel(SB) - 1);
                fr = (ls - lSB(bi)) ./ (lSB(bi + 1) - lSB(bi));
                key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
                i2 = find(st.fg == 2 & Dk.cnt > 0); i1 = find(st.fg == 1 & Dk.cnt > 0);
                [f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
                for j = 1:size(pairs, 1)
                    g2 = pairs(j, 1); g1 = pairs(j, 2);
                    [pP, pS] = polys(st, g2, TPL);
                    inP = poly2mask((real(pP) + HX) / STP + 1, (HY - imag(pP)) / STP + 1, ny, nx);
                    inS = poly2mask((real(pS) + HX) / STP + 1, (HY - imag(pS)) / STP + 1, ny, nx);
                    bg = ~inP & ~inS; ov = inP & inS;
                    dP = bwdist(inP) * STP / ppd; dS = bwdist(inS) * STP / ppd;
                    maps = zeros(ny, nx, K);
                    maps(:, :, 1) = double(inP) - double(inS);
                    for r_ = 1:nR, maps(:, :, 1 + r_) = bg .* ((dP <= RG(r_)) - (dS <= RG(r_))); end
                    for l_ = 1:nL, maps(:, :, 1 + nR + l_) = bg .* (exp(-dP / LG(l_)) - exp(-dS / LG(l_))); end
                    maps(:, :, K - 1) = bg; maps(:, :, K) = ov;
                    V = zeros(n, K, numel(SB));
                    for b = 1:numel(SB)
                        for q = 1:K
                            V(:, q, b) = interp2(imgaussfilt(maps(:, :, q), SB(b), 'Padding', 0), cx, cy, 'linear', 0);
                        end
                    end
                    lo = V(sub2ind(size(V), repmat((1:n)', 1, K), repmat(1:K, n, 1), repmat(bi, 1, K)));
                    hi = V(sub2ind(size(V), repmat((1:n)', 1, K), repmat(1:K, n, 1), repmat(bi + 1, 1, K)));
                    Fv = lo + (hi - lo) .* fr;
                    dPc = interp2(dP, cx, cy); dSc = interp2(dS, cx, cy);
                    L2 = Dk.L(sub2ind(size(Dk.L), rw, g2 * ones(n, 1))); L1 = Dk.L(sub2ind(size(Dk.L), rw, g1 * ones(n, 1)));
                    E2 = Dk.E(sub2ind(size(Dk.E), rw, g2 * ones(n, 1))); E1 = Dk.E(sub2ind(size(Dk.E), rw, g1 * ones(n, 1)));
                    T{end + 1, 1} = table(repmat(string(PN{ip}), n, 1), repmat(string(M), n, 1), repmat(k, n, 1), s.ch(keep), s.area(keep), ...
                        repmat(string(sprintf('%s_%s_%d_%d', PN{ip}, M, k, j)), n, 1), s.r(keep) / ppd, Fv(:, 1), Fv(:, K - 1), Fv(:, K), ...
                        min(dPc, dSc), L2 - L1, E2 - E1, (L2 + L1) / 2, (E2 + E1) / 2, ...
                        'VariableNames', {'pool', 'M', 'k', 'ch', 'area', 'lay', 'rDeg', 'Fobj', 'Fbg', 'Fov', 'dmin', 'v', 'vE', 'cm', 'cmE'}); %#ok<AGROW>
                    FR{end + 1, 1} = single(Fv(:, 2:1 + nR)); FL{end + 1, 1} = single(Fv(:, 2 + nR:1 + nR + nL)); %#ok<AGROW>
                end
                fprintf('features %s %s %s: %d layouts\n', PN{ip}, M, tag, size(pairs, 1));
            end
        end
    end
    T = vertcat(T{:}); FR = vertcat(FR{:}); FL = vertcat(FL{:});
    save(fo, 'T', 'FR', 'FL', 'RG', 'LG', 'SB', 'STP', '-v7.3');
end
T.site = T.M + "_" + string(T.k) + "_" + string(T.ch) + "_" + T.pool;
ok = isfinite(T.v) & isfinite(T.vE); T = T(ok, :); FR = double(FR(ok, :)); FL = double(FL(ok, :));
fprintf('%d observations, %d sites, %d layouts\n', height(T), numel(unique(T.site)), numel(unique(T.lay)));

%% ================= B. fits =================
RES = struct();
for ip = 1:numel(PN)
    for a = 1:3
        g = T.pool == PN{ip} & T.area == a;
        D = prep(T(g, :), FR(g, :), FL(g, :));
        R = fit_all(D, RG, LG, NBOOT);
        R.n = height(D.T); R.nSite = D.ns; R.nLay = numel(unique(D.T.lay)); R.rMed = median(D.T.rDeg);
        RES.(PN{ip})(a) = R;
        fprintf(['%-6s %s (%d obs, %d sites, %d layouts, RF radius %.2f deg)\n   CV R2 x100: stim %.2f | object %.2f | +gradient %.2f | +reach %.2f\n' ...
            '   reach - object %+.2f [%+.2f %+.2f]; gradient - object %+.2f [%+.2f %+.2f]\n' ...
            '   reach fit: R = %.2f deg (%.1f RF radii) [%.2f %.2f], background / object amplitude b/a = %+.2f [%+.2f %+.2f]\n' ...
            '   gradient fit: L = %.2f deg [%.2f %.2f], b/a = %+.2f [%+.2f %+.2f]\n'], ...
            PN{ip}, AREAS{a}, R.n, R.nSite, R.nLay, R.rMed, 100 * R.r2, 100 * R.dRO, 100 * R.dGO, ...
            R.R, R.R / R.rMed, R.Rci, R.baR, R.baRci, R.L, R.Lci, R.baL, R.baLci);
    end
end
save(fullfile(FIG, 'af_results.mat'), 'RES', 'RG', 'LG');

%% ================= C. parameter recovery (grey V1, V4) =================
SC = {'object only', 0, NaN, 0; 'reach 1 deg', 1, 1, 0.5; 'reach 3 deg', 1, 3, 0.5; 'gradient 1 deg', 2, 1, 0.5; 'gradient 3 deg', 2, 3, 0.5; 'surround 1 deg', 1, 1, -0.3};
REC = struct();
for a = 1:2
    g = T.pool == "grey" & T.area == a;
    D = prep(T(g, :), FR(g, :), FL(g, :));
    R0 = RES.grey(a); sdE = R0.resSD;
    win = zeros(size(SC, 1), 3); estR = nan(size(SC, 1), NSIM); dR = estR; dG = estR;
    for sc = 1:size(SC, 1)
        for i = 1:NSIM
            y = R0.a * D.Fobj + R0.c * D.vE;
            switch SC{sc, 2}
                case 1, y = y + SC{sc, 4} * R0.a * D.FR(:, RG == SC{sc, 3});
                case 2, y = y + SC{sc, 4} * R0.a * D.FL(:, LG == SC{sc, 3});
            end
            Ds = D; Ds.v = y + sdE * randn(size(y));
            Rs = fit_all(Ds, RG, LG, 0);
            [~, w_] = max(Rs.r2(2:4)); win(sc, w_) = win(sc, w_) + 1; estR(sc, i) = Rs.R;
            dR(sc, i) = 100 * Rs.dRO(1); dG(sc, i) = 100 * Rs.dGO(1);
        end
        fprintf('recovery grey %s, true %-15s: wins object/gradient/reach %2d/%2d/%2d; fitted reach median %.2f deg; CV gain x100 max reach %.2f gradient %.2f\n', ...
            AREAS{a}, SC{sc, 1}, win(sc, :), median(estR(sc, :)), max(dR(sc, :)), max(dG(sc, :)));
    end
    REC(a).win = win; REC(a).estR = estR; REC(a).dR = dR; REC(a).dG = dG;
end
save(fullfile(FIG, 'af_results.mat'), 'REC', 'SC', '-append');

%% ================= D. common mode on background-only RFs (fill vs reach) =================
CMR = struct(); DB = [1 1.5 2 3 4 6 10];
for ip = 1:numel(PN)
    for a = 1:2
        g = T.pool == PN{ip} & T.area == a & T.Fbg >= 0.98;
        q = T(g, :); x = q.dmin ./ q.rDeg;
        [u, ~, sid] = unique(q.site);
        mu_s = accumarray(sid, q.cm, [], @mean); cm = q.cm - mu_s(sid);
        mu_e = accumarray(sid, q.cmE, [], @mean); cmE = q.cmE - mu_e(sid);
        [~, ~, b] = histcounts(x, DB);
        CMR.(PN{ip})(a).late = binboot(b, sid, cm, numel(DB) - 1, NBOOT);
        CMR.(PN{ip})(a).early = binboot(b, sid, cmE, numel(DB) - 1, NBOOT);
        % slope of the common mode with log distance (site-demeaned), site bootstrap
        CMR.(PN{ip})(a).slope = slopeboot(log(x), cm, sid, NBOOT); CMR.(PN{ip})(a).slopeE = slopeboot(log(x), cmE, sid, NBOOT);
        fprintf('common mode %-6s %s: %d obs, %d sites; slope late %+.4f [%+.4f %+.4f] per log-radius, early %+.4f [%+.4f %+.4f]\n', ...
            PN{ip}, AREAS{a}, height(q), numel(u), CMR.(PN{ip})(a).slope, CMR.(PN{ip})(a).slopeE);
    end
end
save(fullfile(FIG, 'af_results.mat'), 'CMR', 'DB', '-append');

%% ================= E. figures =================
af_figures(RES, REC, SC, CMR, DB, RG, PN, AREAS, FIG);
diary off

%% ===================================================================
function D = prep(T, FR, FL)
D.T = T; D.v = T.v; D.vE = T.vE; D.Fobj = T.Fobj; D.FR = FR; D.FL = FL;
[u, ~, D.sid] = unique(T.site); D.ns = numel(u);
D.w = 1 ./ accumarray(D.sid, 1); D.w = D.w(D.sid);
[~, ~, lid] = unique(T.lay); nl = max(lid); fo = mod(randperm(nl)', 10) + 1; D.fold = fo(lid);
end

function R = fit_all(D, RG, LG, NB)
v = D.v; w = D.w; X0 = D.vE; Xo = [D.Fobj D.vE];
pred = zeros(numel(v), 4);
for f = 1:10
    tr = D.fold ~= f; te = ~tr;
    p = wls(X0(tr), v(tr), w(tr)); pred(te, 1) = X0(te) * p;
    p = wls(Xo(tr, :), v(tr), w(tr)); pred(te, 2) = Xo(te, :) * p;
    [~, il] = gridsel(Xo, D.FL, v, w, tr); X = [Xo D.FL(:, il)]; p = wls(X(tr, :), v(tr), w(tr)); pred(te, 3) = X(te, :) * p;
    [~, ir] = gridsel(Xo, D.FR, v, w, tr); X = [Xo D.FR(:, ir)]; p = wls(X(tr, :), v(tr), w(tr)); pred(te, 4) = X(te, :) * p;
end
e2 = (v - pred) .^ 2; den = sum(w .* v .^ 2);
R.r2 = 1 - sum(w .* e2) / den;                                  % stim, object, +gradient, +reach
all_ = true(numel(v), 1);
p = wls(Xo, v, w); R.a = p(1); R.c = p(2); R.resSD = sqrt(sum(w .* (v - Xo * p) .^ 2) / sum(w));
[~, ir] = gridsel(Xo, D.FR, v, w, all_); p = wls([Xo D.FR(:, ir)], v, w); R.R = RG(ir); R.baR = p(3) / p(1);
[~, il] = gridsel(Xo, D.FL, v, w, all_); p = wls([Xo D.FL(:, il)], v, w); R.L = LG(il); R.baL = p(3) / p(1);
R.dRO = NaN(1, 3); R.dGO = R.dRO; R.Rci = [NaN NaN]; R.Lci = R.Rci; R.baRci = R.Rci; R.baLci = R.Rci;
R.dRO(1) = R.r2(4) - R.r2(2); R.dGO(1) = R.r2(3) - R.r2(2);
if NB == 0, return; end
ns = D.ns; sid = D.sid;
s4 = accumarray(sid, w .* (e2(:, 2) - e2(:, 4)), [ns 1]); s3 = accumarray(sid, w .* (e2(:, 2) - e2(:, 3)), [ns 1]); sd = accumarray(sid, w .* v .^ 2, [ns 1]);
bs = zeros(NB, 6);
for i = 1:NB
    c = accumarray(randi(ns, ns, 1), 1, [ns 1]); wb = w .* c(sid);
    bs(i, 1) = sum(c .* s4) / sum(c .* sd); bs(i, 2) = sum(c .* s3) / sum(c .* sd);
    [~, ir] = gridsel(Xo, D.FR, v, wb, wb > 0); p = wls([Xo D.FR(:, ir)], v, wb); bs(i, 3) = RG(ir); bs(i, 4) = p(3) / p(1);
    [~, il] = gridsel(Xo, D.FL, v, wb, wb > 0); p = wls([Xo D.FL(:, il)], v, wb); bs(i, 5) = LG(il); bs(i, 6) = p(3) / p(1);
end
R.dRO(2:3) = prctile(bs(:, 1), [2.5 97.5]); R.dGO(2:3) = prctile(bs(:, 2), [2.5 97.5]);
R.Rci = prctile(bs(:, 3), [2.5 97.5]); R.baRci = prctile(bs(:, 4), [2.5 97.5]);
R.Lci = prctile(bs(:, 5), [2.5 97.5]); R.baLci = prctile(bs(:, 6), [2.5 97.5]);
end

function [sse, ib] = gridsel(Xo, F, v, w, tr)
sse = inf; ib = 1;
for q = 1:size(F, 2)
    X = [Xo(tr, :) F(tr, q)]; p = wls(X, v(tr), w(tr)); e = sum(w(tr) .* (v(tr) - X * p) .^ 2);
    if e < sse, sse = e; ib = q; end
end
end

function p = wls(X, y, w)
sw = sqrt(w); p = (X .* sw) \ (y .* sw);
end

function o = binboot(b, sid, y, nb, NB)
o = nan(nb, 3);
for i = 1:nb
    g = b == i; if nnz(g) < 30, continue; end
    [~, ~, s2] = unique(sid(g)); sm = accumarray(s2, y(g), [], @mean); ns = numel(sm);
    if ns < 8, continue; end
    o(i, 1) = mean(sm); bs = mean(sm(randi(ns, ns, NB)), 1); o(i, 2:3) = prctile(bs, [2.5 97.5]);
end
end

function o = slopeboot(x, y, sid, NB)
ok = isfinite(x) & isfinite(y); x = x(ok); y = y(ok); sid = sid(ok);
[~, ~, sid] = unique(sid); ns = max(sid);
f = @(wt) sum(wt .* (x - sum(wt .* x) / sum(wt)) .* y) / sum(wt .* (x - sum(wt .* x) / sum(wt)) .^ 2);
o = [f(ones(numel(x), 1)) NaN NaN];
bs = zeros(NB, 1);
for i = 1:NB, c = accumarray(randi(ns, ns, 1), 1, [ns 1]); bs(i) = f(c(sid)); end
o(2:3) = prctile(bs, [2.5 97.5]);
end

function [pP, pS] = polys(st, gi, TPL)
cP = st.cls(gi); cS = 3 - cP;
pP = st.aP(gi) * TPL(cP).w + st.bP(gi);
if st.refl(gi), pS = st.aS(gi) * conj(TPL(cS).w) + st.bS(gi); else, pS = st.aS(gi) * TPL(cS).w + st.bS(gi); end
pP = pP(:); pS = pS(:);
end

function af_figures(RES, REC, SC, CMR, DB, RG, PN, AREAS, FIG)
PC = [0.15 0.15 0.15; 0.18 0.44 0.71; 0.85 0.55 0.15];
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 24 7.5], 'Color', 'w');
TT = {'CV R^2 gain over object-only (x100)', 'Fitted reach R (RF radii)', 'Background / object amplitude (b/a)'};
for pnl = 1:3
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.6 + (pnl - 1) * 7.8 1.2 6.4 5.4]); hold(ax, 'on');
    for ip = 1:numel(PN)
        for a = 1:3
            R = RES.(PN{ip})(a); x = a + (ip - 2) * 0.22;
            switch pnl
                case 1, y = 100 * R.dRO(1); ci = 100 * R.dRO(2:3);
                    plot(ax, x + 0.07, 100 * R.dGO(1), 'd', 'Color', PC(ip, :), 'MarkerSize', 3);
                case 2, y = R.R / R.rMed; ci = R.Rci / R.rMed;
                case 3, y = R.baR; ci = R.baRci;
            end
            plot(ax, [x x], ci, '-', 'Color', PC(ip, :), 'LineWidth', 1);
            plot(ax, x, y, 'o', 'MarkerFaceColor', PC(ip, :), 'MarkerEdgeColor', 'none', 'MarkerSize', 4.5);
        end
    end
    yline(ax, 0, 'Color', [0.75 0.75 0.75]);
    if pnl == 2, set(ax, 'YScale', 'log'); end
    set(ax, 'XTick', 1:3, 'XTickLabel', AREAS, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7); xlim(ax, [0.5 3.5]);
    title(ax, TT{pnl}, 'FontSize', 8, 'FontWeight', 'normal');
    if pnl == 1
        for ip = 1:numel(PN), text(ax, 0.03, 0.97 - 0.08 * (ip - 1), PN{ip}, 'Units', 'normalized', 'Color', PC(ip, :), 'FontSize', 7, 'VerticalAlignment', 'top'); end
        text(ax, 0.03, 0.70, ['o reach, ' char(9671) ' gradient'], 'Units', 'normalized', 'FontSize', 6);
    end
end
exportgraphics(fig, fullfile(FIG, 'af_summary.png'), 'Resolution', 250); close(fig);
% recovery
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 18 7], 'Color', 'w');
for a = 1:numel(REC)
    ax = axes(fig, 'Units', 'centimeters', 'Position', [4.2 + (a - 1) * 7.0 1.2 4.6 5.0]);
    W = REC(a).win ./ sum(REC(a).win, 2);
    imagesc(ax, W); colormap(ax, flipud(gray)); caxis(ax, [0 1]);
    for i = 1:size(W, 1), for j = 1:3, text(ax, j, i, sprintf('%d', REC(a).win(i, j)), 'HorizontalAlignment', 'center', 'FontSize', 7, 'Color', [0.8 0.1 0.1]); end, end
    set(ax, 'XTick', 1:3, 'XTickLabel', {'object', 'gradient', 'reach'}, 'YTick', 1:size(SC, 1), 'FontSize', 7);
    if a == 1, set(ax, 'YTickLabel', SC(:, 1)); else, set(ax, 'YTickLabel', []); end
    title(ax, sprintf('grey %s: winning model (CV)', AREAS{a}), 'FontSize', 8, 'FontWeight', 'normal');
end
exportgraphics(fig, fullfile(FIG, 'af_recovery.png'), 'Resolution', 250); close(fig);
% common mode
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 18 7], 'Color', 'w');
xc = sqrt(DB(1:end - 1) .* DB(2:end));
for a = 1:2
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.6 + (a - 1) * 8.6 1.2 7.0 5.0]); hold(ax, 'on');
    for ip = 1:numel(PN)
        o = CMR.(PN{ip})(a).late; e = CMR.(PN{ip})(a).early; ok = isfinite(o(:, 1));
        if ~any(ok), continue; end
        fill(ax, [xc(ok) fliplr(xc(ok))], [o(ok, 2)' fliplr(o(ok, 3)')], PC(ip, :), 'EdgeColor', 'none', 'FaceAlpha', 0.15);
        plot(ax, xc(ok), o(ok, 1), '-', 'Color', PC(ip, :), 'LineWidth', 1.5);
        plot(ax, xc(isfinite(e(:, 1))), e(isfinite(e(:, 1)), 1), ':', 'Color', PC(ip, :), 'LineWidth', 1);
    end
    yline(ax, 0, 'Color', [0.75 0.75 0.75]); set(ax, 'XScale', 'log', 'Box', 'off', 'TickDir', 'out', 'FontSize', 7);
    xlabel(ax, 'distance to nearest animal (RF radii)', 'FontSize', 8); ylabel(ax, '(T + D)/2, site-centred', 'FontSize', 8);
    title(ax, sprintf('%s background-only RFs: fill -> rises, reach -> falls (dotted = early)', AREAS{a}), 'FontSize', 7, 'FontWeight', 'normal');
end
exportgraphics(fig, fullfile(FIG, 'af_commonmode.png'), 'Resolution', 250); close(fig);
end
