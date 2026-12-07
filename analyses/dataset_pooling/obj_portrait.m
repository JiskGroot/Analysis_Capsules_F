%% obj_portrait.m
% Activity of every RF against its position relative to the two objects
% (2026-11-20). One method, applied to every data set separately:
%   grey: comp_nat, nat_9pos4, lines_dist (N; two parallel capsules)
%   natural scene: comp_back100, comp_half (city + jungle), back_grid4, back_grid_half_NEW1 (city)
%
% Position = closest point on each object's outline. This works for touching,
% curved animals (edge = 0 in every picture) and, for parallel capsules, equals
% the orthogonal cross-section. For each site x picture (one target T, one
% distractor D):
%   dT, dD   signed distance of the RF centre to the T / D outline (deg; < 0 inside)
%   cosang   background RFs: cos of the angle at the RF between its closest T point
%            and closest D point; <= -0.5 (>= 120 deg) = BETWEEN the objects,
%            >= 0.5 (<= 60 deg) = AWAY (outer side, not facing the other object)
%   p        position along target -> distractor:
%              inside T  p = -depth / maxdepth(T)        in [-1, 0]
%              between   p = dT / (dT + dD)              in [ 0, 1]
%              inside D  p = 1 + depth / maxdepth(D)     in [ 1, 2]
% RF centres in the overlap of the two objects are left out.
% Response = late (200-500 ms) and early (40-100 ms) mean for that picture
% (lines_dist: correct trials, colours averaged).
% Output: results/dataset_pooling/gap/obj_portrait/op_obs_<ds>.mat (table X, tb)
% Figures: op_figure.m

if ~exist('REBUILD', 'var'), REBUILD = false; end
SNR_TH = struct('N', 0.7, 'F', 0.5);
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
CACHE = fullfile(OUT, 'sameobj', 'cache'); FIG = fullfile(OUT, 'gap', 'obj_portrait');
if ~isfolder(FIG), mkdir(FIG); end
DSL = {'comp_nat', 'nat_9pos4', 'lines_dist', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'};
POOLOF = containers.Map(DSL, {'grey', 'grey', 'grey', 'scene', 'scene', 'scene', 'scene'});
% px/deg from the session logs (N 2022 25.86, N comp_half 2023 28.93, 2024 22.85, 2025 grids 25.62)
PPD.N = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1', 'lines_dist'}, ...
    {25.86, 25.86, 25.86, 28.93, 22.85, 25.62, 25.86});
PPD.F = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'}, ...
    {22.85, 22.85, 22.85, 22.85, 22.85, 25.62});
diary(fullfile(FIG, 'op_log.txt')); diary on
fprintf('\n==== obj_portrait %s ====\n', datestr(now));

for k = 1:numel(DSL)
    ds = DSL{k}; fo = fullfile(FIG, sprintf('op_obs_%s.mat', ds));
    if isfile(fo) && ~REBUILD, continue; end
    X = cell(0, 1);
    if strcmp(ds, 'lines_dist')
        [X{1}, tb] = build_lines(ROOT, PPD.N(ds));
    else
        for M = 'NF'
            L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = L_.Dk; TPL = Dk.TPL;
            R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim', 'stimMean', 'tbin'); R = add_hi(R, OUT, M, ds);
            st = R.stim; tb = R.tbin; ppd = PPD.(M)(ds);
            LATE = tb >= 200 & tb < 500; EARLY = tb >= 40 & tb < 100;
            s = Dk.site; keep = find(s.snr >= SNR_TH.(M) & ~s.noisy); z = s.c(keep); rw = s.ch(keep);
            key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
            i2 = find(st.fg == 2 & Dk.cnt > 0); i1 = find(st.fg == 1 & Dk.cnt > 0);
            [f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
            ob = cell(size(pairs, 1), 1);
            for j = 1:size(pairs, 1)
                [pP, pS] = polys(st, pairs(j, 1), TPL);
                lt = mean(R.stimMean(rw, pairs(j, :), LATE), 3); er = mean(R.stimMean(rw, pairs(j, :), EARLY), 3);
                o = geom_obs(z, pP, pS, lt, er, ppd);
                ob{j} = [o(:, 1), j * ones(size(o, 1), 1), o(:, 2:end), pairs(j, o(:, 2))'];
            end
            ob = vertcat(ob{:});
            T_ = array2table(ob, 'VariableNames', {'site', 'lay', 'A', 'dT', 'dD', 'p', 'cosang', 'late', 'early', 'stim'});
            T_.site = keep(T_.site); T_.area = s.area(T_.site); T_.ch = s.ch(T_.site); T_.rDeg = s.r(T_.site) / ppd;
            T_.M = repmat(string(M), height(T_), 1);
            X{end + 1, 1} = T_; %#ok<AGROW>
            fprintf('built %s %s: %d sites, %d pictures, %d site x picture obs\n', M, ds, numel(keep), 2 * size(pairs, 1), height(T_));
        end
    end
    X = vertcat(X{:}); X.ds = repmat(string(ds), height(X), 1); X.pool = repmat(string(POOLOF(ds)), height(X), 1);
    save(fo, 'X', 'tb', '-v7.3');
end
diary off

%% ===================================================================
function o = geom_obs(z, pP, pS, lt, er, ppd)
% rows [siteIdx A dT dD p cosang late early] for both target assignments
% (A = 1: P target, response column 1; A = 2: S target, column 2)
n = numel(z);
inP = inpolygon(real(z), imag(z), real(pP), imag(pP)); inS = inpolygon(real(z), imag(z), real(pS), imag(pS));
[dP, nP] = near_poly(z, pP); [dS, nS] = near_poly(z, pS);
mP = maxdepth(pP); mS = maxdepth(pS);
c_ = real((nP - z) .* conj(nS - z)) ./ (abs(nP - z) .* abs(nS - z));
o = cell(2, 1);
for A = 1:2
    if A == 1, iT = inP; iD = inS; dT = dP; dD = dS; mT = mP; mD = mS;
    else,      iT = inS; iD = inP; dT = dS; dD = dP; mT = mS; mD = mP; end
    sdT = dT .* (1 - 2 * iT); sdD = dD .* (1 - 2 * iD);
    p = nan(n, 1);
    p(iT & ~iD) = -dT(iT & ~iD) / mT;
    p(iD & ~iT) = 1 + dD(iD & ~iT) / mD;
    bg = ~iT & ~iD; p(bg) = dT(bg) ./ (dT(bg) + dD(bg));
    g = find(~(iT & iD));
    o{A} = [g, A * ones(numel(g), 1), sdT(g) / ppd, sdD(g) / ppd, p(g), c_(g), lt(g, A), er(g, A)];
end
o = vertcat(o{:});
end

function [X, tb] = build_lines(ROOT, ppd)
% N lines_dist: capsules as polygons, same observation rows as the shapes sets
LD = fullfile(ROOT, 'results', 'dataset_pooling', 'gap', 'lines_dist');
L_ = load(fullfile(LD, 'ld_obs.mat'), 'LAYT', 'site'); LAYT = L_.LAYT; site = L_.site;
C_ = load(fullfile(LD, 'lines_dist_cache_N.mat'), 'TC', 'binc', 'AM'); TC = C_.TC; tb = C_.binc; AM = C_.AM;
ok = AM(:, 9) == 1; nSt = 216;
Wl = double(mean(TC(:, :, tb > 200 & tb < 500), 3)); We = double(mean(TC(:, :, tb > 40 & tb < 100), 3));
ST = nan(nSt, 8); [u, iu] = unique(AM(:, 1)); ST(u, :) = AM(iu, 1:8);
lay = findgroups(ST(:, 2), ST(:, 3), ST(:, 5));
Ls = nan(1024, nSt); Es = Ls;
for z = 1:nSt
    t = ok & AM(:, 1) == z;
    if any(t), Ls(:, z) = mean(Wl(:, t), 2); Es(:, z) = mean(We(:, t), 2); end
end
ob = cell(height(LAYT), 1);
for L = 1:height(LAYT)
    z2 = find(lay == L & ST(:, 4) == 2); z1 = find(lay == L & ST(:, 4) == 1);
    if isempty(z2) || isempty(z1), continue; end
    pP = capsule(LAYT.sA(L), LAYT.tA(L), LAYT.w(L)); pS = capsule(LAYT.sBl(L), LAYT.tBl(L), LAYT.w(L));
    lt = [mean(Ls(site.ch, z2), 2, 'omitnan') mean(Ls(site.ch, z1), 2, 'omitnan')];
    er = [mean(Es(site.ch, z2), 2, 'omitnan') mean(Es(site.ch, z1), 2, 'omitnan')];
    o = geom_obs(site.c, pP, pS, lt, er, ppd);
    ob{L} = [o(:, 1), L * ones(size(o, 1), 1), o(:, 2:end), LAYT.sepLev(L) * ones(size(o, 1), 1)];
end
ob = vertcat(ob{:});
X = array2table(ob, 'VariableNames', {'site', 'lay', 'A', 'dT', 'dD', 'p', 'cosang', 'late', 'early', 'stim'});   % stim = separation level here
X.area = site.area(X.site); X.ch = site.ch(X.site); X.rDeg = site.r(X.site) / ppd; X.M = repmat("N", height(X), 1);
X = X(isfinite(X.late), :);
fprintf('built N lines_dist: %d sites, %d layouts, %d site x picture obs\n', height(site), height(LAYT), height(X));
end

function p = capsule(a, b, w)
u = (b - a) / abs(b - a); th = linspace(-pi / 2, pi / 2, 40);
p = [b + (w / 2) * u .* exp(1i * th), a - (w / 2) * u .* exp(1i * th)].';
end

function R = add_hi(R, OUT, M, ds)
f = fullfile(OUT, sprintf('resp_%s_%s_hi.mat', M, ds));
if ~isfile(f), return; end
H = load(f, 'stimMean', 'chans'); assert(all(H.chans(:)' == 513:1024) && size(R.stimMean, 1) == 512);
R.stimMean = cat(1, R.stimMean, H.stimMean);
end

function [pP, pS] = polys(st, gi, TPL)
cP = st.cls(gi); cS = 3 - cP;
pP = st.aP(gi) * TPL(cP).w + st.bP(gi);
if st.refl(gi), pS = st.aS(gi) * conj(TPL(cS).w) + st.bS(gi); else, pS = st.aS(gi) * TPL(cS).w + st.bS(gi); end
pP = pP(:); pS = pS(:);
end

function [d, q] = near_poly(p, poly)
% distance from points p to the polygon outline, and the closest outline point
a = poly(:); b = a([2:end 1]); ab = b - a; L2 = abs(ab) .^ 2; L2(L2 == 0) = eps;
d = inf(numel(p), 1); q = complex(nan(numel(p), 1));
for s = 1:numel(a)
    t = real((p - a(s)) .* conj(ab(s))) / L2(s); t = min(max(t, 0), 1);
    c = a(s) + t * ab(s); dd = abs(p - c); u = dd < d;
    d(u) = dd(u); q(u) = c(u);
end
end

function m = maxdepth(poly)
% largest distance from the outline of any interior point (inscribed radius)
x = real(poly); y = imag(poly); st = max(range(x), range(y)) / 60;
[gx, gy] = meshgrid(min(x):st:max(x), min(y):st:max(y)); g = gx(:) + 1i * gy(:);
g = g(inpolygon(real(g), imag(g), x, y));
m = max(near_poly(g, poly));
end
