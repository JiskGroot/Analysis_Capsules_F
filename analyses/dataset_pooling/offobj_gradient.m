%% offobj_gradient.m
% Attentional modulation OUTSIDE the objects (first look / feasibility).
% Question: how does the target-vs-distractor modulation fall off with distance
% from the nearer animal's outline, does that fall-off depend on how far away
% the other animal is, and does it differ between V1, V4, IT and between grey
% and city/jungle backgrounds?
%
% Builds on the same-object pools (sameobj_pool.m caches obs_<M>_<ds>.mat, which
% hold sites with true-frame RFs, SNR_day, and per-picture late/early means).
% Observation = site x layout (layout = the same picture with each animal as the
% target) with the RF OFF both animals:
%   V1/V4 : RF disc (radius r) touches neither animal  -> edge distance e > 0
%   IT    : RF centre off both animals and <= IT_MAXF of the RF disc on the animals
% Near object = animal whose outline is closer to the RF centre.
%   m_near = late(near animal is target) - late(near animal is distractor), 200-500 ms
%   e_near / e_far = distance RF edge -> outline of near / far animal (deg)
%   drive  = mean late response over both conditions (normMUA)
% Sites: SNR_day >= 5, not noisy (as sameobj_pool 'day5').
% Statistics (first look): site-level means per bin, 95% CI bootstrap over sites.
%
% Output: results/dataset_pooling/offobj/
%   offobj_obs.mat   table O of all off-object observations (all pools, monkeys, areas)
%   offobj_first.png gradient m_near vs e_near per area x pool (N, F, N+F)
%   offobj_log.txt
%
% Inputs (workspace, optional): IT_MAXF (default 0.10), NBOOT (default 1000)

if ~exist('IT_MAXF', 'var'), IT_MAXF = 0.10; end
if ~exist('NBOOT', 'var'), NBOOT = 1000; end
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
IN = [ROOT 'results\dataset_pooling'];
OUTD = fullfile(IN, 'offobj'); if ~isfolder(OUTD), mkdir(OUTD); end
diary(fullfile(OUTD, 'offobj_log.txt')); diary on
fprintf('\n==== offobj_gradient %s (IT_MAXF %.2f) ====\n', datestr(now), IT_MAXF);

POOL.grey = {'comp_nat', 'nat_9pos4'};
POOL.city = {'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'};
POOL.jungle = {'comp_back100_jungle', 'comp_half_jungle'};
PN = {'grey', 'city', 'jungle'}; AREAS = {'V1', 'V4', 'IT'}; MK = {'N', 'F'};
% px per degree of the stimulus frame (project_px_per_deg / stimulus families)
PPD.N = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'}, ...
    {25.86, 22.85, 25.86, 28.93, 22.85, 25.62});
PPD.F = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'}, ...
    {22.85, 22.85, 22.85, 22.85, 22.85, 25.62});
[gx, gy] = meshgrid(linspace(-1, 1, 9)); in_ = gx .^ 2 + gy .^ 2 <= 1; DISC = gx(in_) + 1i * gy(in_);

O = table();
for ip = 1:3
    for im = 1:2
        M = MK{im};
        for k = 1:numel(POOL.(PN{ip}))
            tag = POOL.(PN{ip}){k}; ds = regexprep(tag, '_jungle$', '');
            S = load(fullfile(IN, 'sameobj', 'cache', sprintf('obs_%s_%s.mat', M, tag)), 'Dk'); D = S.Dk;
            R = load(fullfile(IN, sprintf('resp_%s_%s.mat', M, ds)), 'stim'); st = R.stim;
            ppd = PPD.(M)(ds); TPL = D.TPL; cnt = D.cnt;
            key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
            i2 = find(st.fg == 2 & cnt > 0); i1 = find(st.fg == 1 & cnt > 0);
            [f, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f), i1(loc(f))];
            site = D.site; keep = find(site.snrDay >= 5 & ~site.noisy); sc = site.c(keep); sr = site.r(keep); sa = site.area(keep);
            Dp = sc + sr .* DISC.';
            rows = {};
            for j = 1:size(pairs, 1)
                g2 = pairs(j, 1); g1 = pairs(j, 2); cP = st.cls(g2); cS = 3 - cP;
                pP = st.aP(g2) * TPL(cP).w + st.bP(g2);
                if st.refl(g2), pS = st.aS(g2) * conj(TPL(cS).w) + st.bS(g2); else, pS = st.aS(g2) * TPL(cS).w + st.bS(g2); end
                inP = reshape(inpolygon(real(Dp(:)), imag(Dp(:)), real(pP), imag(pP)), size(Dp));
                inS = reshape(inpolygon(real(Dp(:)), imag(Dp(:)), real(pS), imag(pS)), size(Dp));
                cOn = inpolygon(real(sc), imag(sc), real(pP), imag(pP)) | inpolygon(real(sc), imag(sc), real(pS), imag(pS));
                fObj = mean(inP | inS, 2);
                isIT = sa == 3;
                sel = find(~cOn & ((~isIT & fObj == 0) | (isIT & fObj <= IT_MAXF)));
                if isempty(sel), continue; end
                dP = pdist_poly(sc(sel), pP); dS = pdist_poly(sc(sel), pS);
                rw = site.row(keep(sel));
                mP = D.L(sub2ind(size(D.L), rw, g2 * ones(numel(sel), 1))) - D.L(sub2ind(size(D.L), rw, g1 * ones(numel(sel), 1)));
                mE = D.E(sub2ind(size(D.E), rw, g2 * ones(numel(sel), 1))) - D.E(sub2ind(size(D.E), rw, g1 * ones(numel(sel), 1)));
                drv = (D.L(sub2ind(size(D.L), rw, g2 * ones(numel(sel), 1))) + D.L(sub2ind(size(D.L), rw, g1 * ones(numel(sel), 1)))) / 2;
                nearP = dP <= dS; sg = 2 * nearP - 1;
                dn = min(dP, dS); df = max(dP, dS); r_ = sr(sel);
                n = numel(sel);
                rows{end + 1} = table(repmat(string(M), n, 1), repmat(string(PN{ip}), n, 1), repmat(string(tag), n, 1), ...
                    site.ch(keep(sel)), sa(sel), j * ones(n, 1), sg .* mP, sg .* mE, drv, ...
                    dn / ppd, df / ppd, (dn - r_) / ppd, (df - r_) / ppd, r_ / ppd, fObj(sel), ...
                    'VariableNames', {'M', 'pool', 'ds', 'ch', 'area', 'lay', 'm', 'mEarly', 'drive', 'dNear', 'dFar', 'eNear', 'eFar', 'rf', 'fObj'}); %#ok<AGROW>
            end
            Ok = vertcat(rows{:});
            O = [O; Ok]; %#ok<AGROW>
            for a = 1:3
                q = Ok.area == a;
                fprintf('%s %-8s %-22s %s: %4d sites, %6d obs off-object, eNear median %.2f deg (IQR %.2f-%.2f), eFar median %.2f, rf %.2f\n', ...
                    M, PN{ip}, tag, AREAS{a}, numel(unique(Ok.ch(q))), sum(q), median(Ok.eNear(q)), prctile(Ok.eNear(q), 25), prctile(Ok.eNear(q), 75), median(Ok.eFar(q)), median(Ok.rf(q)));
            end
        end
    end
end
save(fullfile(OUTD, 'offobj_obs.mat'), 'O', 'IT_MAXF', '-v7.3');

%% first look: m_near vs e_near (site means per bin), split by distractor distance
EB = [-Inf 0.5 1 2 4 Inf]; EL = {'<0.5', '0.5-1', '1-2', '2-4', '>4'}; nB = numel(EB) - 1;
fig = figure('Color', 'w', 'Position', [50 50 1300 800]);
CL = [0.15 0.15 0.15; 0.18 0.55 0.34; 0.48 0.27 0.62];      % N+F, distractor far, distractor close
fprintf('\nLate modulation m_near (200-500) by RF-edge distance to the near animal, site means, N+F equal weight\n');
for ip = 1:3
    for a = 1:3
        ax = subplot(3, 3, (a - 1) * 3 + ip); hold(ax, 'on');
        q0 = O.pool == PN{ip} & O.area == a;
        if a == 3, x0 = O.dNear; else, x0 = O.eNear; end    % IT: centre distance (RF disc may overlap)
        rel = O.eFar - O.eNear;                               % extra distance to the distractor
        spl = {true(height(O), 1), rel >= 2, rel < 2};
        for s = 1:3
            mu = nan(nB, 1); lo = mu; hi = mu; ns = mu;
            for b = 1:nB
                q = q0 & spl{s} & x0 >= EB(b) & x0 < EB(b + 1);
                [mu(b), lo(b), hi(b), ns(b)] = site_boot(O(q, :), NBOOT);
            end
            xs = (1:nB) + (s - 2) * 0.12;
            if s == 1
                errorbar(ax, xs, mu, mu - lo, hi - mu, 'o-', 'Color', CL(s, :), 'MarkerFaceColor', CL(s, :), 'LineWidth', 1.2, 'CapSize', 0);
                fprintf('%-6s %s: %s  (sites %s)\n', PN{ip}, AREAS{a}, sprintf('%+.3f [%+.3f %+.3f]  ', [mu lo hi]'), mat2str(ns'));
            else
                errorbar(ax, xs, mu, mu - lo, hi - mu, 'o', 'Color', CL(s, :), 'MarkerSize', 4, 'CapSize', 0);
            end
        end
        yline(ax, 0, ':');
        set(ax, 'XTick', 1:nB, 'XTickLabel', EL, 'TickDir', 'out', 'Box', 'off', 'FontSize', 8); xlim(ax, [0.5 nB + 0.5]);
        if a == 3, xlabel(ax, 'RF centre - near outline (deg)'); else, xlabel(ax, 'RF edge - near outline (deg)'); end
        if ip == 1, ylabel(ax, sprintf('%s  m_{near} (normMUA)', AREAS{a})); end
        if a == 1, title(ax, PN{ip}); end
    end
end
annotation(fig, 'textbox', [0.01 0.95 0.98 0.05], 'String', ...
    'Off-object late modulation (near animal target - distractor), 200-500 ms; black = all, green = distractor >= 2 deg further than near animal, purple = < 2 deg', ...
    'EdgeColor', 'none', 'FontSize', 9);
exportgraphics(fig, fullfile(OUTD, 'offobj_first.png'), 'Resolution', 150);
diary off

%% ===================================================================
function d = pdist_poly(p, poly)
% distance from points p (complex, n x 1) to the closed polygon outline poly
a = poly(:); b = a([2:end 1]); ab = b - a; L2 = abs(ab) .^ 2; L2(L2 == 0) = eps;
d = inf(numel(p), 1);
for s = 1:numel(a)
    t = real((p - a(s)) .* conj(ab(s))) / L2(s); t = min(max(t, 0), 1);
    d = min(d, abs(p - (a(s) + t * ab(s))));
end
end

function [mu, lo, hi, ns] = site_boot(T, NB)
% N+F equal weight; site = monkey x channel x dataset-independent channel mean
mu = NaN; lo = NaN; hi = NaN; ns = 0;
if isempty(T), return; end
key = T.M + "_" + string(T.area) + "_" + string(T.ch);
[uk, ~, g] = unique(key); sm = accumarray(g, T.m, [], @mean); mk = extractBefore(uk, "_");
ns = numel(uk); ok = [any(mk == "N"), any(mk == "F")];
if ns < 3, return; end
v = {sm(mk == "N"), sm(mk == "F")}; v = v(ok);
mu = mean(cellfun(@mean, v));
bs = zeros(NB, 1);
for i = 1:NB, bs(i) = mean(cellfun(@(x) mean(x(randi(numel(x), numel(x), 1))), v)); end
lo = prctile(bs, 2.5); hi = prctile(bs, 97.5);
end
