%% bg_extent.m
% Does attentional modulation stay in the target object, or does it spread into
% the background up to the distractor?  (2026-11-20)
%
% Observation = recording site x picture. Every picture is shown twice, with
% either object as the target, so for each site x picture and each target
% assignment:
%   T - D = response with this target - response to the identical picture with
%           the roles swapped (same RF, same image, same background)
% Natural-scene sets with two backgrounds (comp_back100, comp_half) are split
% into city and jungle pictures, so T and D always share the background image.
%
% Geometry (closest point on each outline, true RF frame, deg):
%   dT, dD   RF centre to the target / distractor outline (< 0 inside)
%   r        RF radius;  fT, fD = fraction of the RF disc on target / distractor
% Classes used downstream (bg_figure.m):
%   on target       fT == 1, fD == 0  (reference, = 100 %)
%   clear background fT == 0, fD == 0 (the RF disc touches neither object)
%
% Data sets (each built separately; per-trial 200-500 / 40-100 ms means):
%   grey   comp_nat, nat_9pos4 (N, F);  lines_dist (N; two parallel capsules)
%   scene  comp_back100, comp_half (city / jungle), back_grid4, back_grid_half_NEW1 (city)
% Sites: lines SNR (N > 0.7, F > 0.5), not noisy.
% Output: results/dataset_pooling/gap/bg_extent/bge_obs_<ds>.mat (table X)

if ~exist('REBUILD', 'var'), REBUILD = false; end
if ~exist('SNR_TH', 'var'), SNR_TH = struct('N', 0.7, 'F', 0.5); end      % workspace override allowed
if ~exist('TAG', 'var'), TAG = ''; end                                     % suffix of the cache file
if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
CACHE = fullfile(OUT, 'sameobj', 'cache'); FIG = fullfile(OUT, 'gap', 'bg_extent');
if ~isfolder(FIG), mkdir(FIG); end
if ~exist('DSL', 'var'), DSL = {'comp_nat', 'nat_9pos4', 'lines_dist', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'}; end
POOLOF = containers.Map({'comp_nat', 'nat_9pos4', 'lines_dist', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'}, ...
    {'grey', 'grey', 'grey', 'scene', 'scene', 'scene', 'scene'});
TWOBK = {'comp_back100', 'comp_half'};                         % city (2) and jungle (1) trials in one file
PPD.N = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1', 'lines_dist'}, ...
    {25.86, 22.85, 25.86, 28.93, 22.85, 25.62, 25.86});
PPD.F = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'}, ...
    {22.85, 22.85, 22.85, 22.85, 22.85, 25.62});
[gx, gy] = meshgrid(linspace(-1, 1, 15)); in_ = gx .^ 2 + gy .^ 2 <= 1; DISC = gx(in_) + 1i * gy(in_);
th = exp(1i * linspace(0, 2 * pi, 49)); DISC = [DISC; th(1:end - 1).'];
diary(fullfile(FIG, 'bge_build_log.txt')); diary on
fprintf('\n==== bg_extent build %s ====\n', datestr(now));

for k = 1:numel(DSL)
    ds = DSL{k}; fo = fullfile(FIG, sprintf('bge_obs_%s%s.mat', ds, TAG));
    if isfile(fo) && ~REBUILD, continue; end
    if strcmp(ds, 'lines_dist')
        X = build_lines(ROOT, PPD.N(ds), DISC);
    else
        X = cell(0, 1);
        for M = MONKEYS
            L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = L_.Dk; TPL = Dk.TPL; s = Dk.site;
            R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim', 'trialStim', 'Wlate', 'Wearly');
            st = R.stim; ts = R.trialStim; Wl = R.Wlate; We = R.Wearly;
            fh = fullfile(OUT, sprintf('resp_%s_%s_hi.mat', M, ds));
            if isfile(fh)
                H = load(fh, 'Wlate', 'Wearly', 'chans', 'trialStim'); assert(isequal(H.trialStim, ts) && all(H.chans(:)' == 513:1024));
                Wl = [Wl; H.Wlate]; We = [We; H.Wearly]; %#ok<AGROW>
            end
            nT = numel(ts);
            if ismember(ds, TWOBK)
                Cv = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, ds)), 'T'); K_ = load(fullfile(CACHE, sprintf('bk_%s_%s.mat', M, ds)), 'AL8');
                assert(height(Cv.T) == nT); bkT = K_.AL8(Cv.T.trial); BKS = [2 1];             % 2 = city, 1 = jungle
            else
                bkT = ones(nT, 1); BKS = 1;
            end
            ppd = PPD.(M)(ds);
            keep = find(s.snr >= SNR_TH.(M) & ~s.noisy); z = s.c(keep); rr = s.r(keep); rw = s.ch(keep);
            key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
            i2 = find(st.fg == 2); i1 = find(st.fg == 1);
            [f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
            Dp = z + rr .* DISC.';
            ob = cell(size(pairs, 1), numel(BKS));
            for j = 1:size(pairs, 1)
                [pP, pS] = polys(st, pairs(j, 1), TPL);
                G = geom(z, rr, Dp, pP, pS);
                for b = 1:numel(BKS)
                    t2 = ts == pairs(j, 1) & bkT == BKS(b); t1 = ts == pairs(j, 2) & bkT == BKS(b);
                    if ~any(t2) || ~any(t1), continue; end
                    lt = [mean(Wl(rw, t2), 2) mean(Wl(rw, t1), 2)]; er = [mean(We(rw, t2), 2) mean(We(rw, t1), 2)];
                    o = rows(G, lt, er, ppd);
                    ob{j, b} = [o, repmat([j, BKS(b), min(nnz(t2), nnz(t1))], size(o, 1), 1)];
                end
            end
            ob = vertcat(ob{:});
            T_ = array2table(ob, 'VariableNames', {'site', 'A', 'dT', 'dD', 'fT', 'fD', 'late', 'lateSw', 'early', 'earlySw', 'pic', 'bk', 'nTr'});
            T_.r = rr(T_.site) / ppd; T_.ch = rw(T_.site); T_.area = s.area(keep(T_.site)); T_.M = repmat(string(M), height(T_), 1);
            X{end + 1, 1} = T_; %#ok<AGROW>
            fprintf('built %s %s: %d sites, %d picture pairs (x %d backgrounds), %d rows\n', M, ds, numel(keep), size(pairs, 1), numel(BKS), height(T_));
        end
        X = vertcat(X{:});
    end
    X.ds = repmat(string(ds), height(X), 1); X.pool = repmat(string(POOLOF(ds)), height(X), 1);
    save(fo, 'X', '-v7.3');
end
diary off

%% ===================================================================
function G = geom(z, rr, Dp, pP, pS)
% closest-point distances (signed) and RF-disc coverage of both objects
iP = reshape(inpolygon(real(Dp(:)), imag(Dp(:)), real(pP), imag(pP)), size(Dp));
iS = reshape(inpolygon(real(Dp(:)), imag(Dp(:)), real(pS), imag(pS)), size(Dp));
G.ov = any(iP & iS, 2);                                         % disc reaches the overlap of the two objects
G.fP = mean(iP, 2); G.fS = mean(iS, 2);
cP = inpolygon(real(z), imag(z), real(pP), imag(pP)); cS = inpolygon(real(z), imag(z), real(pS), imag(pS));
G.dP = near_poly(z, pP) .* (1 - 2 * cP); G.dS = near_poly(z, pS) .* (1 - 2 * cS);
G.n = numel(z); G.r = rr;
end

function o = rows(G, lt, er, ppd)
% both target assignments: A = 1 (P target, column 1), A = 2 (S target, column 2)
g = find(~G.ov);
o1 = [g, ones(numel(g), 1), G.dP(g) / ppd, G.dS(g) / ppd, G.fP(g), G.fS(g), lt(g, 1), lt(g, 2), er(g, 1), er(g, 2)];
o2 = [g, 2 * ones(numel(g), 1), G.dS(g) / ppd, G.dP(g) / ppd, G.fS(g), G.fP(g), lt(g, 2), lt(g, 1), er(g, 2), er(g, 1)];
o = [o1; o2];
end

function X = build_lines(ROOT, ppd, DISC)
% N lines_dist: capsules as polygons; per-stimulus means over correct trials, colours averaged
LD = fullfile(ROOT, 'results', 'dataset_pooling', 'gap', 'lines_dist');
L_ = load(fullfile(LD, 'ld_obs.mat'), 'LAYT', 'site'); LAYT = L_.LAYT; site = L_.site;
C_ = load(fullfile(LD, 'lines_dist_cache_N.mat'), 'TC', 'binc', 'AM'); TC = C_.TC; tb = C_.binc; AM = C_.AM;
ok = AM(:, 9) == 1; nSt = 216;
Wl = double(mean(TC(:, :, tb > 200 & tb < 500), 3)); We = double(mean(TC(:, :, tb > 40 & tb < 100), 3));
ST = nan(nSt, 8); [u, iu] = unique(AM(:, 1)); ST(u, :) = AM(iu, 1:8);
lay = findgroups(ST(:, 2), ST(:, 3), ST(:, 5));
z = site.c; rr = site.r; Dp = z + rr .* DISC.';
ob = cell(height(LAYT), 1);
for L = 1:height(LAYT)
    z2 = find(lay == L & ST(:, 4) == 2); z1 = find(lay == L & ST(:, 4) == 1);
    t2 = ok & ismember(AM(:, 1), z2); t1 = ok & ismember(AM(:, 1), z1);
    if ~any(t2) || ~any(t1), continue; end
    pP = capsule(LAYT.sA(L), LAYT.tA(L), LAYT.w(L)); pS = capsule(LAYT.sBl(L), LAYT.tBl(L), LAYT.w(L));
    G = geom(z, rr, Dp, pP, pS);
    lt = [mean(Wl(site.ch, t2), 2) mean(Wl(site.ch, t1), 2)]; er = [mean(We(site.ch, t2), 2) mean(We(site.ch, t1), 2)];
    o = rows(G, lt, er, ppd);
    ob{L} = [o, repmat([L, LAYT.sepLev(L), min(nnz(t2), nnz(t1))], size(o, 1), 1)];
end
ob = vertcat(ob{:});
X = array2table(ob, 'VariableNames', {'site', 'A', 'dT', 'dD', 'fT', 'fD', 'late', 'lateSw', 'early', 'earlySw', 'pic', 'bk', 'nTr'});   % bk = separation level here
X.r = rr(X.site) / ppd; X.ch = site.ch(X.site); X.area = site.area(X.site); X.M = repmat("N", height(X), 1);
X = X(isfinite(X.late) & isfinite(X.lateSw), :);
fprintf('built N lines_dist: %d sites, %d layouts, %d rows\n', height(site), height(LAYT), height(X));
end

function p = capsule(a, b, w)
u = (b - a) / abs(b - a); th = linspace(-pi / 2, pi / 2, 40);
p = [b + (w / 2) * u .* exp(1i * th), a - (w / 2) * u .* exp(1i * th)].';
end

function [pP, pS] = polys(st, gi, TPL)
cP = st.cls(gi); cS = 3 - cP;
pP = st.aP(gi) * TPL(cP).w + st.bP(gi);
if st.refl(gi), pS = st.aS(gi) * conj(TPL(cS).w) + st.bS(gi); else, pS = st.aS(gi) * TPL(cS).w + st.bS(gi); end
pP = pP(:); pS = pS(:);
end

function d = near_poly(p, poly)
a = poly(:); b = a([2:end 1]); ab = b - a; L2 = abs(ab) .^ 2; L2(L2 == 0) = eps;
d = inf(numel(p), 1);
for s = 1:numel(a)
    t = real((p - a(s)) .* conj(ab(s))) / L2(s); t = min(max(t, 0), 1);
    d = min(d, abs(p - (a(s) + t * ab(s))));
end
end
