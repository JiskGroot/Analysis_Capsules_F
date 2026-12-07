%% lines_gap.m
% Does target enhancement stay on the target line, or spread into the space
% between the target and the distractor?  Lines stimuli, N and F (2026-12-02).
%
% Stimulus: two straight capsules (target T, distractor D) from one shared
% start point s, equal length, opening angle 21-48 deg. Every layout is shown
% with either arm as target and with both colour assignments.
%
% Measure, per site x layout (one value per layout, T fixed):
%   T = the arm that is target in the attention-2 stimuli (col 4 == 2) of that layout
%   v = mean response with T as target - mean response with the other arm as target
%       (same pictures, colours balanced), late 200-500 ms; vE = same at 40-100 ms.
%   Responses normalised per site: (x - spont) / (max colour x window response - spont)
%   (same normalisation as the lines movies).
%
% Geometry, in each layout's own coordinates (deg):
%   dT, dD  RF centre to the T / D capsule edge (< 0 inside)
%   RF      THINGS RF maps mapped onto the verified shapes V1 frame (FRAME = 'shapes', default);
%           r = mean(szx, szy) / 4 x the same scale. FRAME = 'things' = raw THINGS px (wrong scale, see frame_verify.m)
%           The map is read from the sameobj comp_nat cache: N scale 0.77 since frame_fix_v4.m
%           (onset calibration + model-free RF peaks + px/deg; was the diluted regression 0.666), F 0.851.
%   class   1 outer side of T | 2 on T | 3 between T and D (inside the angle, and angle closest-T / RF / closest-D
%           >= ANGMIN = 120 deg; lines arms meet at 21-48 deg, so lines between RFs are >= 132 deg, as animals_gap.m) | 4 on D | 5 outer side of D | 0 other
%           (junction where both arms overlap, beyond the tips, behind s)
%   gap     between RFs: edge-to-edge distance T->D through the RF (perpendiculars), deg
%   u       between RFs: relative position in the gap (0 = T edge, 1 = D edge)
% Projection onto one canonical stimulus (N stim 38, F stim 37; T = its t_fig arm):
%   outer side / on an arm: along-arm and perpendicular distance in arm widths;
%   between: same radius (in widths), same relative position u across the gap.
%   Every layout's T arm lands on the canonical T arm and its D arm on the canonical D arm.
% Sites: lines SNR (best of colour x early/late) >= 0.7 (N) / 0.5 (F).
% Output: results/dataset_pooling/gap/lines_gap/lg_obs.mat (table O, canonical geometry CAN)

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
RES = [ROOT 'results\']; DM = [ROOT 'data\data_mat\'];
OUTD = fullfile(RES, 'dataset_pooling', 'gap', 'lines_gap'); if ~isfolder(OUTD), mkdir(OUTD); end
addpath(genpath(fullfile(ROOT, 'Analysis_Capsules-main', 'core')));
AREAS = {'V1', 'V4', 'IT'};
PPD = struct('N', 25.86, 'F', 22.85); EXS = struct('N', 38, 'F', 37); SNRTH = struct('N', 0.7, 'F', 0.5);
RESPF = struct('N', 'Resp_capsules_N_d12.mat', 'F', 'Resp_capsules_F_d12_daycorr.mat');
SNRF = struct('N', 'SNR_capsules_N_d12.mat', 'F', 'SNR_capsules_F_d12_daycorr.mat');
toZ = @(q) complex(q(1) + 512, 384 - q(2));               % ALLCOORDS (y up, centred) -> screen px as complex

if ~exist('FRAME', 'var'), FRAME = 'shapes'; end            % 'shapes' (verified, default since 2026-12-03) or 'things' (raw THINGS px)
if ~exist('ANGMIN', 'var'), ANGMIN = 120; end                  % between: angle closest-T / RF / closest-D >= ANGMIN (as animals_gap.m)
FIT = struct();
for M = 'NF'                                                  % THINGS -> shapes true frame, recovered from the sameobj cache (V4/IT rows)
    Dk = load(fullfile(RES, 'dataset_pooling', 'sameobj', 'cache', sprintf('obs_%s_comp_nat.mat', M)), 'Dk'); s2 = Dk.Dk.site;
    TH = load([DM sprintf('THINGS_RF1s_%s.mat', M)]); q = find(s2.area >= 2);
    zt = double(TH.all_centrex(s2.ch(q))) + 1i * double(TH.all_centrey(s2.ch(q))); zt = zt(:);
    pp = [zt ones(numel(zt), 1)] \ s2.c(q); FIT.(M) = pp;
    fprintf('%s THINGS -> shapes frame: scale %.3f, rotation %.1f deg, shift (%.1f, %.1f) px; max residual %.2g px\n', M, abs(pp(1)), angle(pp(1)) * 180 / pi, real(pp(2)), imag(pp(2)), max(abs([zt ones(numel(zt), 1)] * pp - s2.c(q))));
end
Oc = cell(0, 1); CAN = struct();
for M = 'NF'
    ppd = PPD.(M);
    G_ = load([RES sprintf('Tall_IT_lines_%s.mat', M)]); AC = G_.ALLCOORDS;
    if isfield(G_, 'ALLTAB'), TAB = double(G_.ALLTAB); else, TAB = double(G_.RTAB384); end
    nSt = size(TAB, 1);
    R = load([RES RESPF.(M)]); R = R.R; assert(size(R.meanAct, 2) == nSt);
    tw = R.timeWindows; bL = tw(:, 1) >= 200 & tw(:, 2) <= 500; bE = tw(:, 1) >= 40 & tw(:, 2) <= 100;
    LATE = mean(R.meanAct(:, :, bL), 3); EARLY = mean(R.meanAct(:, :, bE), 3);
    S3 = load([RES SNRF.(M)]); S3 = S3.R;
    TH = load([DM sprintf('THINGS_RF1s_%s.mat', M)]);
    % stimulus geometry
    s = complex(nan(nSt, 1)); tF = s; tB = s;
    for k = 1:nSt, c = AC.(sprintf('stim_%d', k)); s(k) = toZ(c.s); tF(k) = toZ(c.t_fig); tB(k) = toZ(c.t_back); end
    w = TAB(:, 7); att = TAB(:, 4);
    % layouts: same s and same pair of arm ends
    e1 = min([tF tB], [], 2, 'ComparisonMethod', 'real'); e2 = tF + tB - e1;
    key = round([real(s) imag(s) real(e1) imag(e1) real(e2) imag(e2) w]);
    [~, ~, lay] = unique(key, 'rows'); nL = max(lay);
    LG = struct('s', {}, 'tT', {}, 'tD', {}, 'w', {}, 'iT', {}, 'iD', {});
    for L = 1:nL
        ii = find(lay == L); i2 = ii(att(ii) == 2);
        assert(~isempty(i2) && all(abs(tF(i2) - tF(i2(1))) < 1e-6), 'layout %d: attention-2 stimuli disagree on the target arm', L);
        T_ = tF(i2(1)); D_ = e1(ii(1)) + e2(ii(1)) - T_;
        LG(L).s = s(ii(1)); LG(L).tT = T_; LG(L).tD = D_; LG(L).w = w(ii(1));
        LG(L).iT = ii(abs(tF(ii) - T_) < 1e-6); LG(L).iD = ii(abs(tB(ii) - T_) < 1e-6);
        assert(numel(LG(L).iT) == numel(LG(L).iD) && numel(LG(L).iT) + numel(LG(L).iD) == numel(ii));
    end
    ex = EXS.(M); C = struct('s', s(ex), 'tT', tF(ex), 'tD', tB(ex), 'w', w(ex), 'ppd', ppd);
    CAN.(M) = C;
    fprintf('%s: %d stimuli -> %d layouts (%s stimuli each); canonical stim %d\n', M, nSt, nL, mat2str(unique(accumarray(lay, 1))'), ex);

    for a = 1:3
        fA = sprintf('Tall_%s_lines_%s.mat', AREAS{a}, M);
        if isfile([RES fA]), Q = load([RES fA]); else, Q = load([DM fA]); end
        fn = fieldnames(Q); TT = Q.(fn{startsWith(fn, 'Tall')});
        if isfield(Q, 'RFrange'), ch = Q.RFrange(:); else, ch = (1:height(TT(1).T))'; end
        n = numel(ch);
        z = complex(TH.all_centrex(ch)' + 512, 384 - TH.all_centrey(ch)');
        assert(max(abs(z - complex(TT(1).T.x_px(1:n), TT(1).T.y_px(1:n))), [], 'omitnan') < 1e-6);
        rpx = (TH.all_szx(ch)' + TH.all_szy(ch)') / 4;
        if strcmp(FRAME, 'shapes')
            % THINGS map coordinates are not screen px of the attention rig: map them with the
            % similarity transform that puts THINGS onto the verified V1 RF frame of the 2022/2024
            % shapes sessions (same screen; sameobj_pool.m fit; frame_verify.m)
            zt = double(TH.all_centrex(ch)') + 1i * double(TH.all_centrey(ch)');
            zt(abs(zt) > 1000) = NaN;                                   % THINGS outliers (F array 1)
            zs = FIT.(M)(1) * zt + FIT.(M)(2);                          % centred, y up
            z = complex(real(zs) + 512, 384 - imag(zs)); rpx = abs(FIT.(M)(1)) * rpx;
        end
        % SNR + normalisation (as the lines movies)
        D3 = S3; D3.meanAct = S3.meanAct(ch, :, :); D3.meanSqAct = S3.meanSqAct(ch, :, :);
        SN = compute_snr_per_color_sites(D3, TT, (1:n)', 'Verbose', false);
        best = max([SN.yellowEarly(:) SN.yellowLate(:) SN.purpleEarly(:) SN.purpleLate(:)], [], 2);
        top = max([SN.muYellowEarly(:) SN.muYellowLate(:) SN.muPurpleEarly(:) SN.muPurpleLate(:)], [], 2);
        base = SN.muSpont(:); sc = top - base; sc(~(sc > 0)) = NaN;
        keep = find(best >= SNRTH.(M) & isfinite(sc) & isfinite(z) & isfinite(rpx));
        fprintf('  %s %s: %d sites, %d kept (SNR >= %.1f, RF map ok)\n', M, AREAS{a}, n, numel(keep), SNRTH.(M));
        Yl = (LATE(ch(keep), :) - base(keep)) ./ sc(keep); Ye = (EARLY(ch(keep), :) - base(keep)) ./ sc(keep);
        zk = z(keep); rk = rpx(keep) / ppd;
        rows = cell(nL, 1);
        for L = 1:nL
            g = LG(L);
            v = mean(Yl(:, g.iT), 2) - mean(Yl(:, g.iD), 2); vE = mean(Ye(:, g.iT), 2) - mean(Ye(:, g.iD), 2);
            P = place(zk, g, C, ANGMIN);
            rows{L} = [keep, repmat(L, numel(keep), 1), v, vE, P.dT / ppd, P.dD / ppd, rk, P.cls, P.gap / ppd, P.u, ...
                real(P.zc), imag(P.zc), P.alongT / ppd, repmat(g.w / ppd, numel(keep), 1), best(keep)];
        end
        X = array2table(vertcat(rows{:}), 'VariableNames', {'site', 'lay', 'v', 'vE', 'dT', 'dD', 'r', 'cls', 'gap', 'u', 'xc', 'yc', 'along', 'w', 'snr'});
        X.ch = ch(X.site); X.area = repmat(a, height(X), 1); X.M = repmat(string(M), height(X), 1);
        X = X(isfinite(X.v), :);
        fprintf('     rows %d: outerT %d onT %d between %d onD %d outerD %d other %d\n', height(X), arrayfun(@(c) nnz(X.cls == c), [1 2 3 4 5 0]));
        Oc{end + 1, 1} = X; %#ok<SAGROW>
    end
end
O = vertcat(Oc{:});
LFIT = FIT; save(fullfile(OUTD, 'lg_obs.mat'), 'O', 'CAN', 'AREAS', 'PPD', 'LFIT', 'FRAME', '-v7.3');
fprintf('saved %s (%d rows)\n', fullfile(OUTD, 'lg_obs.mat'), height(O));

%% ===================================================================
function P = place(z, g, C, ANGMIN)
% labels + distances in the layout's own geometry, and position on the canonical stimulus
h = g.w / 2; L = abs(g.tT - g.s);
dT = dseg(z, g.s, g.tT) - h; dD = dseg(z, g.s, g.tD) - h;
uT = (g.tT - g.s) / abs(g.tT - g.s); sg = sign(angle((g.tD - g.s) / (g.tT - g.s))); th = abs(angle((g.tD - g.s) / (g.tT - g.s)));
zs = (z - g.s) / uT; if sg < 0, zs = conj(zs); end           % T axis along +x, D at +th
ang = angle(zs); rho = abs(zs);
pT = rho .* sin(ang); aT = rho .* cos(ang); pD = rho .* sin(th - ang); aD = rho .* cos(th - ang);
cls = zeros(numel(z), 1);
cls(dT >= 0 & ang <= 0 & aT >= 0 & aT <= L) = 1;
cls(dT >= 0 & dD >= 0 & ang > 0 & ang < th & aT <= L & aD <= L) = 3;
cls(dD >= 0 & ang >= th & aD >= 0 & aD <= L) = 5;
cls(dT < 0 & dD >= 0) = 2; cls(dD < 0 & dT >= 0) = 4;
% T and D must lie on opposite sides of a between RF (as animals_gap.m): drops wedge RFs at the junction
fT = nseg(z, g.s, g.tT); fD = nseg(z, g.s, g.tD); angW = abs(angle((fD - z) ./ (fT - z))) * 180 / pi;
cls(cls == 3 & ~(angW >= ANGMIN)) = 0;
gp = nan(numel(z), 1); u = gp; b = cls == 3;
gp(b) = (pT(b) - h) + (pD(b) - h); u(b) = (pT(b) - h) ./ gp(b);
% canonical stimulus
k = C.w / g.w; hc = C.w / 2;
uTc = (C.tT - C.s) / abs(C.tT - C.s); sc = sign(angle((C.tD - C.s) / (C.tT - C.s))); thc = abs(angle((C.tD - C.s) / (C.tT - C.s)));
zc = complex(nan(numel(z), 1));                                % in the canonical rotated frame first
iT = ang <= th / 2 & pT < h & aT >= 0; iD = ang > th / 2 & pD < h & aD >= 0; iG = ~iT & ~iD & ang > 0 & ang < th;
zc(iT) = k * complex(aT(iT), pT(iT));
zc(iD) = exp(1i * thc) * k .* complex(aD(iD), -pD(iD));
if any(iG)
    rc = rho(iG) * k; ut = (pT(iG) - h) ./ ((pT(iG) - h) + (pD(iG) - h));
    lo = asin(min(1, hc ./ rc)); hi = thc - lo; ok = lo < hi & isfinite(ut);
    ac = ang(iG) * thc / th;                                   % fallback: no gap at that radius
    a0 = lo; a1 = hi;
    for it = 1:40
        am = (a0 + a1) / 2; f = (rc .* sin(am) - hc) - ut .* (rc .* sin(am) + rc .* sin(thc - am) - 2 * hc);
        up = f > 0; a1(up) = am(up); a0(~up) = am(~up);
    end
    ac(ok) = (a0(ok) + a1(ok)) / 2;
    zc(iG) = rc .* exp(1i * ac);
end
if sc < 0, zc = conj(zc); end
zc = C.s + uTc * zc;
P = struct('dT', dT, 'dD', dD, 'cls', cls, 'gap', gp, 'u', u, 'zc', zc, 'alongT', aT);
end

function c = nseg(p, a, b)
ab = b - a; t = real((p - a) .* conj(ab)) / abs(ab) ^ 2; t = min(max(t, 0), 1); c = a + t * ab;
end

function d = dseg(p, a, b)
ab = b - a; t = real((p - a) .* conj(ab)) / abs(ab) ^ 2; t = min(max(t, 0), 1);
d = abs(p - (a + t * ab));
end
