%% lines_tc.m
% Lines dataset observations with time courses, in the same form as the
% gA_attention.m observation files, for the spread comparison (spread_compare.m).
%
% Layouts as lines_gap.m: same start s + same pair of arm ends (two straight
% capsules from s). For an RF whose centre lies on one arm and whose disc does
% not reach the other arm (RF_EXCL 'disc', as gA_attention.m):
%   m(t) = mean response with that arm the target - mean with the other arm the target
%   d    = distance along that arm from the start s (deg) = geodesic distance from the cue
%   edge = arm half-width (deg)
% Responses: R.meanAct per site x stimulus x time window, normalised as the lines
% movies / lines_gap.m ((resp - spont) / (max colour response - spont)); sites
% with lines SNR >= 0.7 (N) / 0.5 (F); RF centres in the verified shapes frame
% (THINGS -> shapes fit LFIT from lines_gap.m, saved in lg_obs.mat).
% Output: results/dataset_pooling/gL/gL[_V4]_<M>.mat (O, TC, tbin)

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
RES = [ROOT 'results\']; DM = [ROOT 'data\data_mat\'];
OUTD = fullfile(RES, 'dataset_pooling', 'gL'); if ~isfolder(OUTD), mkdir(OUTD); end
addpath(genpath(fullfile(ROOT, 'Analysis_Capsules-main', 'core')));
if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
PPD = struct('N', 25.86, 'F', 22.85); SNRTH = struct('N', 0.7, 'F', 0.5);
RESPF = struct('N', 'Resp_capsules_N_d12.mat', 'F', 'Resp_capsules_F_d12_daycorr.mat');
SNRF = struct('N', 'SNR_capsules_N_d12.mat', 'F', 'SNR_capsules_F_d12_daycorr.mat');
toZ = @(q) complex(q(1) + 512, 384 - q(2));
LG_ = load(fullfile(RES, 'dataset_pooling', 'gap', 'lines_gap', 'lg_obs.mat'), 'LFIT'); FIT = LG_.LFIT;
AREAS = {'V1', ''; 'V4', '_V4'};

for M = MONKEYS
    ppd = PPD.(M);
    G_ = load([RES sprintf('Tall_IT_lines_%s.mat', M)]); AC = G_.ALLCOORDS;
    if isfield(G_, 'ALLTAB'), TAB = double(G_.ALLTAB); else, TAB = double(G_.RTAB384); end
    nSt = size(TAB, 1);
    R = load([RES RESPF.(M)]); R = R.R; assert(size(R.meanAct, 2) == nSt);
    tw = double(R.timeWindows); tbin = mean(tw, 2)'; inb = tbin >= -100 & tbin <= 500;
    fprintf('%s: %d time windows, %g-%g ms, width %g ms\n', M, size(tw, 1), tw(1, 1), tw(end, 2), tw(1, 2) - tw(1, 1));
    S3 = load([RES SNRF.(M)]); S3 = S3.R;
    TH = load([DM sprintf('THINGS_RF1s_%s.mat', M)]);
    s = complex(nan(nSt, 1)); tF = s; tB = s;
    for k = 1:nSt, c = AC.(sprintf('stim_%d', k)); s(k) = toZ(c.s); tF(k) = toZ(c.t_fig); tB(k) = toZ(c.t_back); end
    w = TAB(:, 7);
    e1 = min([tF tB], [], 2, 'ComparisonMethod', 'real'); e2 = tF + tB - e1;
    key = round([real(s) imag(s) real(e1) imag(e1) real(e2) imag(e2) w]);
    [~, ~, lay] = unique(key, 'rows'); nL = max(lay);
    for a = 1:size(AREAS, 1)
        fA = sprintf('Tall_%s_lines_%s.mat', AREAS{a, 1}, M);
        if isfile([RES fA]), Q = load([RES fA]); else, Q = load([DM fA]); end
        fn = fieldnames(Q); TT = Q.(fn{startsWith(fn, 'Tall')});
        if isfield(Q, 'RFrange'), ch = Q.RFrange(:); else, ch = (1:height(TT(1).T))'; end
        n = numel(ch);
        zt = double(TH.all_centrex(ch)') + 1i * double(TH.all_centrey(ch)');
        zt(abs(zt) > 1000) = NaN;
        zs = FIT.(M)(1) * zt + FIT.(M)(2);
        z = complex(real(zs) + 512, 384 - imag(zs));
        rpx = abs(FIT.(M)(1)) * (TH.all_szx(ch)' + TH.all_szy(ch)') / 4;
        D3 = S3; D3.meanAct = S3.meanAct(ch, :, :); D3.meanSqAct = S3.meanSqAct(ch, :, :);
        SN = compute_snr_per_color_sites(D3, TT, (1:n)', 'Verbose', false);
        best = max([SN.yellowEarly(:) SN.yellowLate(:) SN.purpleEarly(:) SN.purpleLate(:)], [], 2);
        top = max([SN.muYellowEarly(:) SN.muYellowLate(:) SN.muPurpleEarly(:) SN.muPurpleLate(:)], [], 2);
        base = SN.muSpont(:); sc = top - base; sc(~(sc > 0)) = NaN;
        keep = find(best >= SNRTH.(M) & isfinite(sc) & isfinite(z) & isfinite(rpx));
        Y = (double(R.meanAct(ch(keep), :, inb)) - base(keep)) ./ sc(keep);      % site x stim x time
        zk = z(keep); rk = rpx(keep);
        O = struct('ch', [], 'lay', [], 'd', [], 'edge', [], 'L', [], 'w', []); TC = [];
        for L = 1:nL
            ii = find(lay == L);
            A1 = tF(ii(1)); A2 = e1(ii(1)) + e2(ii(1)) - A1; sL = s(ii(1)); h = w(ii(1)) / 2;
            for arm = 1:2
                if arm == 1, X = A1; Yo = A2; else, X = A2; Yo = A1; end
                iX = ii(abs(tF(ii) - X) < 1e-6); iY = ii(abs(tF(ii) - Yo) < 1e-6);
                if isempty(iX) || isempty(iY), continue; end
                dOwn = dseg(zk, sL, X) - h; dOth = dseg(zk, sL, Yo) - h;
                u = (X - sL) / abs(X - sL); al = real((zk - sL) * conj(u));
                sel = find(dOwn < 0 & dOth - rk >= 0 & al >= 0);
                if isempty(sel), continue; end
                m = squeeze(mean(Y(sel, iX, :), 2) - mean(Y(sel, iY, :), 2));
                if numel(sel) == 1, m = m(:)'; end
                O.ch = [O.ch; ch(keep(sel))]; O.lay = [O.lay; L * ones(numel(sel), 1)];
                O.d = [O.d; al(sel) / ppd]; O.edge = [O.edge; h / ppd * ones(numel(sel), 1)];
                O.L = [O.L; abs(X - sL) / ppd * ones(numel(sel), 1)]; O.w = [O.w; ones(numel(sel), 1)];
                TC = [TC; m]; %#ok<AGROW>
            end
        end
        ok = all(isfinite(TC), 2); O = structfun(@(v) v(ok, :), O, 'UniformOutput', false); TC = TC(ok, :);
        tb = tbin(inb); AREA = AREAS{a, 1};
        save(fullfile(OUTD, sprintf('gL%s_%s.mat', AREAS{a, 2}, M)), 'O', 'TC', 'tb', 'AREA', 'ppd', '-v7.3');
        fprintf('  %s %s: %d sites kept, %d layouts, %d observations (%d sites), arm length %.1f-%.1f deg\n', M, AREA, ...
            numel(keep), nL, numel(O.d), numel(unique(O.ch)), min(O.L), max(O.L));
    end
end

function d = dseg(p, a, b)
ab = b - a; t = real((p - a) .* conj(ab)) / abs(ab) ^ 2; t = min(max(t, 0), 1);
d = abs(p - (a + t * ab));
end
