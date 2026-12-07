%% frame_verify2.m
% Joint calibration of the RF frame from the onset response (2026-12-03; see frame_verify.m).
% Screen RF = k * (RF source position) + (dx, dy), radius k * r. Per site, correlation across
% stimuli of the 40-100 ms response with predicted object coverage; Fisher mean over sites.
% Grid over k, dx, dy; 95% CI of the best k from 500 site bootstraps (per-site r kept per config).
% Sources tested (centred, y up, screen px):
%   lines  : raw THINGS px (old lines_gap frame) -> best k = THINGS -> screen scale
%   lines  : V1 RF files x true scale (shapes frame, as used for the animals)
%   comp_nat: RF positions as used in the animal analyses
% Output: results/dataset_pooling/gap/frame_verify/fv2_log.txt, fv2.mat

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
RES = [ROOT 'results\']; DM = [ROOT 'data\data_mat\'];
OUT = fullfile(RES, 'dataset_pooling'); CACHE = fullfile(OUT, 'sameobj', 'cache');
OUTD = fullfile(OUT, 'gap', 'frame_verify');
KS = 0.6:0.025:1.4; DXY = -30:10:30; NB = 500; HX = 512; HY = 384; rng(3);
[gx, gy] = meshgrid(linspace(-1, 1, 9)); in_ = gx .^ 2 + gy .^ 2 <= 1; DISC = gx(in_) + 1i * gy(in_);
LG = load(fullfile(OUT, 'gap', 'lines_gap', 'lg_obs.mat'), 'O'); LG = LG.O;
XS = struct('N', load(fullfile(OUT, 'gap', 'nat_xsection', 'xs_obs.mat'), 'X'), 'F', load(fullfile(OUT, 'gap', 'nat_xsection', 'xs_obs_F.mat'), 'X'));
diary(fullfile(OUTD, 'fv2_log.txt')); diary on
fprintf('\n==== frame_verify2 %s ====\n', datestr(now));
RESU = {};
for M = 'NF'
    TH = load([DM sprintf('THINGS_RF1s_%s.mat', M)]);
    Dk = load(fullfile(CACHE, sprintf('obs_%s_comp_nat.mat', M)), 'Dk'); Dk = Dk.Dk; s2 = Dk.site;
    % ---- lines stimuli and onset responses
    G_ = load([RES sprintf('Tall_IT_lines_%s.mat', M)]); AC = G_.ALLCOORDS;
    if isfield(G_, 'ALLTAB'), TAB = double(G_.ALLTAB); else, TAB = double(G_.RTAB384); end
    nSt = size(TAB, 1);
    RF_ = struct('N', 'Resp_capsules_N_d12.mat', 'F', 'Resp_capsules_F_d12_daycorr.mat');
    R = load([RES RF_.(M)]); R = R.R; tw = R.timeWindows; bE = tw(:, 1) >= 40 & tw(:, 2) <= 100;
    EARLY = mean(R.meanAct(:, :, bE), 3);
    maskL = false(2 * HY, 2 * HX, nSt);
    for j = 1:nSt
        c = AC.(sprintf('stim_%d', j)); sP = double(c.s(1)) + 1i * double(c.s(2));
        for e = {c.t_fig, c.t_back}
            p = capsule(sP, double(e{1}(1)) + 1i * double(e{1}(2)), TAB(j, 7));
            maskL(:, :, j) = maskL(:, :, j) | poly2mask(real(p) + HX, HY - imag(p), 2 * HY, 2 * HX);
        end
    end
    % ---- comp_nat stimuli and onset responses (animal analysis frame)
    keep = find(s2.snr >= -inf & ~s2.noisy);
    Rc = load(fullfile(OUT, sprintf('resp_%s_comp_nat.mat', M)), 'stim', 'trialStim', 'Wearly'); st = Rc.stim; ts = Rc.trialStim;
    We = double(Rc.Wearly); H = load(fullfile(OUT, sprintf('resp_%s_comp_nat_hi.mat', M)), 'Wearly'); We = [We; double(H.Wearly)];
    okS = find(accumarray(ts, 1, [height(st) 1]) > 0); Ec = zeros(size(We, 1), numel(okS));
    for j = 1:numel(okS), Ec(:, j) = mean(We(:, ts == okS(j)), 2); end
    maskC = false(2 * HY, 2 * HX, numel(okS));
    for j = 1:numel(okS)
        [pP, pS] = polys(st, okS(j), Dk.TPL);
        maskC(:, :, j) = poly2mask(real(pP) + HX, HY - imag(pP), 2 * HY, 2 * HX) | poly2mask(real(pS) + HX, HY - imag(pS), 2 * HY, 2 * HX);
    end
    for a = 1:2
        ch = unique(LG.ch(LG.M == M & LG.area == a));
        zt = double(TH.all_centrex(ch)') + 1i * double(TH.all_centrey(ch)'); rt = (double(TH.all_szx(ch)') + double(TH.all_szy(ch)')) / 4;
        zt(abs(zt) > 1000) = NaN;
        RESU(end + 1, :) = {M, sprintf('lines %s, raw THINGS', AREAS_(a)), fitk(zt, rt, EARLY(ch, :), maskL, KS, DXY, DISC, HX, HY, NB)}; %#ok<SAGROW>
        sa = s2(s2.area == a, :); [f_, i_] = ismember(ch, sa.ch); z2 = nan(numel(ch), 1); r2 = z2; z2(f_) = sa.c(i_(f_)); r2(f_) = sa.r(i_(f_));
        RESU(end + 1, :) = {M, sprintf('lines %s, animal-analysis frame', AREAS_(a)), fitk(z2, r2, EARLY(ch, :), maskL, KS, DXY, DISC, HX, HY, NB)}; %#ok<SAGROW>
        u = unique(XS.(M).X{1}.site(XS.(M).X{1}.area == a));
        RESU(end + 1, :) = {M, sprintf('comp_nat %s, animal-analysis frame', AREAS_(a)), fitk(s2.c(keep(u)), s2.r(keep(u)), Ec(s2.ch(keep(u)), :), maskC, KS, DXY, DISC, HX, HY, NB)}; %#ok<SAGROW>
        if a == 1                                                  % V1 THINGS on comp_nat: THINGS -> screen scale from the animal stimuli
            zt2 = double(TH.all_centrex(s2.ch(keep(u)))) + 1i * double(TH.all_centrey(s2.ch(keep(u)))); zt2 = zt2(:); zt2(abs(zt2) > 1000) = NaN;
            rt2 = (double(TH.all_szx(s2.ch(keep(u)))) + double(TH.all_szy(s2.ch(keep(u))))) / 4;
            RESU(end + 1, :) = {M, 'comp_nat V1, raw THINGS', fitk(zt2, rt2(:), Ec(s2.ch(keep(u)), :), maskC, KS, DXY, DISC, HX, HY, NB)}; %#ok<SAGROW>
        end
    end
end
for i = 1:size(RESU, 1)
    q = RESU{i, 3};
    fprintf('%s %-36s %3d sites: best k %.3f [%.3f %.3f], dx %+d dy %+d px, r %.3f (r at k = 1, no shift: %.3f)\n', RESU{i, 1}, RESU{i, 2}, q.n, q.k, q.ci, q.dx, q.dy, q.r, q.r1);
end
save(fullfile(OUTD, 'fv2.mat'), 'RESU', 'KS', 'DXY');
diary off

%% ===================================================================
function a = AREAS_(i)
L = {'V1', 'V4', 'IT'}; a = L{i};
end

function q = fitk(z, r, resp, mask, KS, DXY, DISC, HX, HY, NB)
z = z(:); r = r(:); ok = isfinite(z) & isfinite(r) & all(isfinite(resp), 2); z = z(ok); r = r(ok); resp = resp(ok, :);
nS = numel(z); nSt = size(mask, 3);
[KK, XX, YY] = ndgrid(KS, DXY, DXY); nC = numel(KK);
Rz = zscore(resp, 0, 2);
RR = nan(nS, nC);
M2 = reshape(mask, [], nSt);
for c = 1:nC
    P = KK(c) * (z + r .* DISC.') + XX(c) + 1i * YY(c);
    col = round(real(P) + HX); row = round(HY - imag(P));
    okp = col >= 1 & col <= 2 * HX & row >= 1 & row <= 2 * HY;
    lin = sub2ind([2 * HY, 2 * HX], min(max(row, 1), 2 * HY), min(max(col, 1), 2 * HX));
    cov = zeros(nS, nSt); np = size(lin, 2);
    for j = 1:nSt, v = M2(lin(:), j) & okp(:); cov(:, j) = sum(reshape(v, nS, np), 2) / np; end
    sd = std(cov, 0, 2); cz = (cov - mean(cov, 2)) ./ sd;
    rr = sum(cz .* Rz, 2) / (nSt - 1); rr(~(sd > 0)) = NaN;
    RR(:, c) = atanh(max(min(rr, 0.999), -0.999));
end
sc = mean(RR, 1, 'omitnan'); [~, b] = max(sc);
kb = nan(NB, 1);
for i = 1:NB
    w = accumarray(randi(nS, nS, 1), 1, [nS 1]); R2 = RR; R2(isnan(R2)) = 0; nn = w' * isfinite(RR);
    [~, bb] = max((w' * R2) ./ nn); kb(i) = KK(bb);
end
c1 = find(abs(KK - 1) < 1e-9 & XX == 0 & YY == 0);
q = struct('n', nS, 'k', KK(b), 'dx', XX(b), 'dy', YY(b), 'r', tanh(sc(b)), 'r1', tanh(sc(c1)), 'ci', prctile(kb, [2.5 97.5]));
end

function p = capsule(a, b, w)
u = (b - a) / abs(b - a); th = linspace(-pi / 2, pi / 2, 30);
p = [b + (w / 2) * u .* exp(1i * th), a - (w / 2) * u .* exp(1i * th)].';
end

function [pP, pS] = polys(st, gi, TPL)
cP = st.cls(gi); cS = 3 - cP;
pP = st.aP(gi) * TPL(cP).w(:) + st.bP(gi);
if st.refl(gi), pS = st.aS(gi) * conj(TPL(cS).w(:)) + st.bS(gi); else, pS = st.aS(gi) * TPL(cS).w(:) + st.bS(gi); end
end
