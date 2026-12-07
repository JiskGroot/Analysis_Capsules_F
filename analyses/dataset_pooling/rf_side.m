%% rf_side.m
% Does background modulation depend on WHICH side of the target the RF is on?
% (2026-11-20; follow-up of rf_sees.m)
%
% Same observation as rf_sees: site x picture, the RF disc classified relative to
% the animal A it is nearest to (each animal in turn), the RF never touching the
% other animal O or the overlap. Background RFs are split by side:
%   between : RF centre inside the convex hull of A and O together, but outside
%             the hull of A and the hull of O alone -> background lying between
%             the two animals (facing the other animal)
%   away    : RF centre outside the hull of A and O -> background on the outer
%             side of A, not facing the other animal
%   (centres in a concavity of one animal's own hull are left out)
% Classes
%   1 on A            disc entirely on A
%   2 edge            0 < fraction on A < 1
%   3 between, close  RF edge <= 1 RF radius from A
%   4 between, further 1-3 RF radii
%   5 away, close     <= 1 RF radius
%   6 away, further   1-3 RF radii
% Modulation = T - D (A target minus O target, same picture), late 200-500 ms.
% Stats as rf_sees (site means, N+F = mean of monkeys, bootstrap sites in monkey).
% Output: results/dataset_pooling/gap/rf_side/

if ~exist('REBUILD', 'var'), REBUILD = false; end
NB = 1000;
SNR_TH = struct('N', 0.7, 'F', 0.5);
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
CACHE = fullfile(OUT, 'sameobj', 'cache'); FIG = fullfile(OUT, 'gap', 'rf_side');
if ~isfolder(FIG), mkdir(FIG); end
POOL.grey = {'comp_nat', 'nat_9pos4'};
POOL.scene = {'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'};
PN = fieldnames(POOL); AREAS = {'V1', 'V4', 'IT'};
CLS = {'on A', 'edge', 'between, close', 'between, further', 'away, close', 'away, further'};
NC = numel(CLS);
[gx, gy] = meshgrid(linspace(-1, 1, 15)); in_ = gx .^ 2 + gy .^ 2 <= 1; DISC = gx(in_) + 1i * gy(in_);
th = exp(1i * linspace(0, 2 * pi, 49)); DISC = [DISC; th(1:end - 1).'];
diary(fullfile(FIG, 'rfside_log.txt')); diary on
fprintf('\n==== rf_side %s ====\n', datestr(now));
rng(1);

%% ---------------- build ----------------
fo = fullfile(FIG, 'rfside_sites.mat');
if isfile(fo) && ~REBUILD
    load(fo, 'S', 'O', 'tb');
else
    S = cell(0, 1); O = cell(0, 1);
    for ip = 1:numel(PN)
        SETS = POOL.(PN{ip});
        for k = 1:numel(SETS)
            ds = SETS{k};
            for M = 'NF'
                L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = L_.Dk; TPL = Dk.TPL;
                R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim', 'stimMean', 'tbin'); R = add_hi(R, OUT, M, ds);
                st = R.stim; tb = R.tbin; nb = numel(tb);
                s = Dk.site; pass = s.snr >= SNR_TH.(M) & ~s.noisy;
                key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
                i2 = find(st.fg == 2 & Dk.cnt > 0); i1 = find(st.fg == 1 & Dk.cnt > 0);
                [f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
                keep = find(pass); z = s.c(keep); r = s.r(keep); rw = s.ch(keep); n = numel(keep);
                Dp = z + r .* DISC.';
                TT = zeros(n, NC, nb); DD = TT; NN = zeros(n, NC); FA = NN;
                ob = cell(0, 1);
                for j = 1:size(pairs, 1)
                    g2 = pairs(j, 1); g1 = pairs(j, 2);
                    [pP, pS] = polys(st, g2, TPL);
                    iP = reshape(inpolygon(real(Dp(:)), imag(Dp(:)), real(pP), imag(pP)), size(Dp));
                    iS = reshape(inpolygon(real(Dp(:)), imag(Dp(:)), real(pS), imag(pS)), size(Dp));
                    ov = any(iP & iS, 2); fP = mean(iP, 2); fS = mean(iS, 2);
                    dP = near_poly(z, pP); dS = near_poly(z, pS);
                    hP = hullin(z, pP); hS = hullin(z, pS); hB = hullin(z, [pP; pS]);
                    btw = hB & ~hP & ~hS; awy = ~hB;
                    for A = 1:2
                        if A == 1, fA = fP; fO = fS; dA = dP; dO = dS; gT = g2; gD = g1;
                        else,      fA = fS; fO = fP; dA = dS; dO = dP; gT = g1; gD = g2; end
                        e = dA ./ r - 1; eO = dO ./ r - 1;
                        c = zeros(n, 1);
                        c(fA == 1) = 1;
                        c(fA > 0 & fA < 1) = 2;
                        bg = fA == 0 & dA < dO;
                        c(bg & btw & e <= 1) = 3; c(bg & btw & e > 1 & e <= 3) = 4;
                        c(bg & awy & e <= 1) = 5; c(bg & awy & e > 1 & e <= 3) = 6;
                        c(ov | fO > 0) = 0;
                        u = find(c > 0); if isempty(u), continue; end
                        xT = double(R.stimMean(rw(u), gT, :)); xD = double(R.stimMean(rw(u), gD, :));
                        ii = sub2ind([n NC], u, c(u));
                        for b = 1:nb
                            tmp = TT(:, :, b); tmp(ii) = tmp(ii) + xT(:, 1, b); TT(:, :, b) = tmp;
                            tmp = DD(:, :, b); tmp(ii) = tmp(ii) + xD(:, 1, b); DD(:, :, b) = tmp;
                        end
                        NN(ii) = NN(ii) + 1; FA(ii) = FA(ii) + fA(u);
                        ob{end + 1, 1} = [keep(u), j * ones(numel(u), 1), A * ones(numel(u), 1), c(u), e(u), eO(u), fA(u), ...
                            gT * ones(numel(u), 1), gD * ones(numel(u), 1)]; %#ok<AGROW>
                    end
                end
                TT = TT ./ NN; DD = DD ./ NN; FA = FA ./ NN;
                S{end + 1, 1} = table(repmat(string(PN{ip}), n, 1), repmat(string(M), n, 1), repmat(string(ds), n, 1), s.ch(keep), s.area(keep), ...
                    TT, DD, NN, FA, 'VariableNames', {'pool', 'M', 'ds', 'ch', 'area', 'T', 'D', 'n', 'fA'}); %#ok<AGROW>
                ob = vertcat(ob{:});
                O{end + 1, 1} = array2table(ob, 'VariableNames', {'site', 'lay', 'A', 'cls', 'e', 'eO', 'fA', 'gT', 'gD'}); %#ok<AGROW>
                O{end}.M = repmat(string(M), height(O{end}), 1); O{end}.ds = repmat(string(ds), height(O{end}), 1);
                fprintf('built %s %s %s: %d sites, obs per class %s\n', PN{ip}, M, ds, n, mat2str(accumarray(ob(:, 4), 1, [NC 1])'));
            end
        end
    end
    S = vertcat(S{:}); O = vertcat(O{:});
    save(fo, 'S', 'O', 'tb', '-v7.3');
end
LATE = tb >= 200 & tb < 500; EARLY = tb >= 40 & tb < 100;
S.mk = 1 + (S.M == "F");
mL = squeeze(mean(S.T(:, :, LATE) - S.D(:, :, LATE), 3));
mE = squeeze(mean(S.T(:, :, EARLY) - S.D(:, :, EARLY), 3));

%% ---------------- numbers ----------------
% per class: % of on-object modulation; paired between - away (sites with both, same distance band)
RES = struct();
for ip = 1:numel(PN)
    for a = 1:3
        q = S.pool == PN{ip} & S.area == a; mk = S.mk(q); V = mL(q, :); VE = mE(q, :);
        mu = nan(1, NC); ns = zeros(1, NC); pcE = nan(1, NC);
        for c = 1:NC, ns(c) = sum(isfinite(V(:, c))); mu(c) = wpool(V(:, c), mk, ones(size(mk))); end
        ref = mu(1);
        for c = 1:NC, pcE(c) = 100 * wpool(VE(:, c), mk, ones(size(mk))) / ref; end
        % paired difference between - away within sites (close: 3 vs 5, further: 4 vs 6)
        dC = V(:, 3) - V(:, 5); dF = V(:, 4) - V(:, 6);
        dCE = VE(:, 3) - VE(:, 5);
        bs = nan(NB, NC); bd = nan(NB, 2);
        for i = 1:NB
            w = rsw(mk); r1 = wpool(V(:, 1), mk, w);
            for c = 1:NC, bs(i, c) = 100 * wpool(V(:, c), mk, w) / r1; end
            bd(i, :) = 100 * [wpool(dC, mk, w) wpool(dF, mk, w)] / r1;
        end
        pc = [100 * mu / ref; prctile(bs, [2.5 97.5])];
        pd = [100 * [wpool(dC, mk, ones(size(mk))) wpool(dF, mk, ones(size(mk)))] / ref; prctile(bd, [2.5 97.5])];
        pdE = 100 * wpool(dCE, mk, ones(size(mk))) / ref;
        RES.(PN{ip})(a) = struct('mu', mu, 'pc', pc, 'pcE', pcE, 'n', ns, 'pd', pd, 'pdE', pdE, ...
            'nd', [sum(isfinite(dC)) sum(isfinite(dF))]);
        fprintf('%-6s %s  on-object modulation %+.3f (n %d)\n', PN{ip}, AREAS{a}, ref, ns(1));
        for c = 2:NC
            fprintf('   %-18s %5.0f%% [%4.0f %4.0f]  early %+4.0f%%  n %d sites\n', CLS{c}, pc(1, c), pc(2, c), pc(3, c), pcE(c), ns(c));
        end
        fprintf('   between - away (same site), close  %+5.0f%% [%4.0f %4.0f] early %+4.0f%% n %d;  further %+5.0f%% [%4.0f %4.0f] n %d\n', ...
            pd(1, 1), pd(2, 1), pd(3, 1), pdE, sum(isfinite(dC)), pd(1, 2), pd(2, 2), pd(3, 2), sum(isfinite(dF)));
    end
end
% distance check: mean RF-edge distance to A and to the other animal per class
for ip = 1:numel(PN)
    o = O(ismember(O.ds, POOL.(PN{ip})), :);
    for c = 3:NC
        q = o.cls == c;
        fprintf('%-6s %-17s  obs %6d  median dist to A %.2f, to other %.2f RF radii\n', PN{ip}, CLS{c}, nnz(q), median(o.e(q)), median(o.eO(q)));
    end
end
save(fullfile(FIG, 'rfside_results.mat'), 'RES', 'CLS');
diary off

%% ===================================================================
function m = wpool(v, mk, w)
c = [];
for M = 1:2
    s = mk == M & isfinite(v) & w > 0;
    if nnz(s) >= 3, c(end + 1) = sum(w(s) .* v(s)) / sum(w(s)); end %#ok<AGROW>
end
m = mean(c); if isempty(c), m = NaN; end
end

function w = rsw(mk)
w = zeros(numel(mk), 1);
for M = 1:2
    s = find(mk == M); if isempty(s), continue; end
    w = w + accumarray(s(randi(numel(s), numel(s), 1)), 1, [numel(mk) 1]);
end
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

function in = hullin(z, p)
k = convhull(real(p), imag(p));
in = inpolygon(real(z), imag(z), real(p(k)), imag(p(k)));
end

function d = near_poly(p, poly)
a = poly(:); b = a([2:end 1]); ab = b - a; L2 = abs(ab) .^ 2; L2(L2 == 0) = eps;
d = inf(numel(p), 1);
for s = 1:numel(a)
    t = real((p - a(s)) .* conj(ab(s))) / L2(s); t = min(max(t, 0), 1);
    d = min(d, abs(p - (a(s) + t * ab(s))));
end
end
