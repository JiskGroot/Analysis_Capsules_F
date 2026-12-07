%% frame_verify.m
% Are the RFs placed correctly on the stimuli in the gap analyses? (2026-12-03)
% The RF of a site is fixed on the screen (relative to fixation = screen centre); only the
% objects move between stimuli. If the RF positions and the stimulus outlines are in the
% same frame, the early visual response (40-100 ms) of a site should follow how much of
% its RF disc is covered by an object, across stimuli.
% Test: RF centre and radius scaled by k about the screen centre (and y mirrored or not);
% per site, correlation across stimuli between onset response and predicted coverage;
% Fisher-mean over sites. The analysis frame is k = 1, y as used. The best k should be ~1.
%   animals : comp_nat (grey), comp_back100 (scene); RFs exactly as in nat_xsection /
%             animals_gap (sameobj cache: V1 RF files x true scale, V4 via THINGS fit)
%   lines   : THINGS RF centres in screen px exactly as in lines_gap.m
% Sites: the ones used in the gap analyses. V1 and V4 (IT RFs cover most stimuli).
% Output: results/dataset_pooling/gap/frame_verify/fv_scan.png, fv_log.txt, fv.mat

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
RES = [ROOT 'results\']; DM = [ROOT 'data\data_mat\'];
OUT = fullfile(RES, 'dataset_pooling'); CACHE = fullfile(OUT, 'sameobj', 'cache');
OUTD = fullfile(OUT, 'gap', 'frame_verify'); if ~isfolder(OUTD), mkdir(OUTD); end
addpath(genpath(fullfile(ROOT, 'Analysis_Capsules-main', 'core')));
KS = 0.5:0.025:1.5; SY = [1 -1]; HX = 512; HY = 384;
[gx, gy] = meshgrid(linspace(-1, 1, 9)); in_ = gx .^ 2 + gy .^ 2 <= 1; DISC = gx(in_) + 1i * gy(in_);
XS = load(fullfile(OUT, 'gap', 'nat_xsection', 'xs_obs.mat'), 'X'); XSF = load(fullfile(OUT, 'gap', 'nat_xsection', 'xs_obs_F.mat'), 'X');
LG = load(fullfile(OUT, 'gap', 'lines_gap', 'lg_obs.mat'), 'O'); LG = LG.O;
diary(fullfile(OUTD, 'fv_log.txt')); diary on
fprintf('\n==== frame_verify %s ====\n', datestr(now));
R_ = struct(); tests = {};
for M = 'NF'
    if M == 'N', XX = XS.X; else, XX = XSF.X; end
    % ---------------- animals
    for k = 1:2
        ds = char(XX{k}.ds(1));
        Dk = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = Dk.Dk; s = Dk.site; TPL = Dk.TPL;
        keep = find(s.snr >= -inf & ~s.noisy);                      % site index of the _all caches
        R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim', 'trialStim', 'Wearly'); st = R.stim; ts = R.trialStim;
        We = double(R.Wearly); fh = fullfile(OUT, sprintf('resp_%s_%s_hi.mat', M, ds));
        if isfile(fh), H = load(fh, 'Wearly'); We = [We; double(H.Wearly)]; end %#ok<AGROW>
        nSt = height(st); cnt = accumarray(ts, 1, [nSt 1]); okS = find(cnt > 0);
        E = zeros(size(We, 1), nSt); for j = okS', E(:, j) = mean(We(:, ts == j), 2); end
        mask = false(2 * HY, 2 * HX, numel(okS));
        for j = 1:numel(okS)
            [pP, pS] = polys(st, okS(j), TPL);
            mask(:, :, j) = poly2mask(real(pP) + HX, HY - imag(pP), 2 * HY, 2 * HX) | poly2mask(real(pS) + HX, HY - imag(pS), 2 * HY, 2 * HX);
        end
        Y = XX{k};
        for a = 1:2
            u = unique(Y.site(Y.area == a));                         % analysed sites (index into keep)
            z = s.c(keep(u)); r = s.r(keep(u)); ch = s.ch(keep(u));
            resp = E(ch, okS);
            sc = scan(z, r, resp, mask, KS, SY, DISC, HX, HY, 'centred');
            tests(end + 1, :) = {M, sprintf('%s %s', ds, AREAS_(a)), sc, numel(u), numel(okS)}; %#ok<SAGROW>
        end
    end
    % ---------------- lines
    G_ = load([RES sprintf('Tall_IT_lines_%s.mat', M)]); AC = G_.ALLCOORDS;
    if isfield(G_, 'ALLTAB'), TAB = double(G_.ALLTAB); else, TAB = double(G_.RTAB384); end
    nSt = size(TAB, 1);
    RF_ = struct('N', 'Resp_capsules_N_d12.mat', 'F', 'Resp_capsules_F_d12_daycorr.mat');
    R = load([RES RF_.(M)]); R = R.R; tw = R.timeWindows; bE = tw(:, 1) >= 40 & tw(:, 2) <= 100;
    EARLY = mean(R.meanAct(:, :, bE), 3);
    TH = load([DM sprintf('THINGS_RF1s_%s.mat', M)]);
    mask = false(2 * HY, 2 * HX, nSt);
    for j = 1:nSt
        c = AC.(sprintf('stim_%d', j)); sP = cplx(c.s); w = TAB(j, 7);
        for e = {c.t_fig, c.t_back}
            p = capsule(sP, cplx(e{1}), w);                           % centred, y up
            mask(:, :, j) = mask(:, :, j) | poly2mask(real(p) + HX, HY - imag(p), 2 * HY, 2 * HX);
        end
    end
    for a = 1:2
        ch = unique(LG.ch(LG.M == M & LG.area == a));
        z = double(TH.all_centrex(ch)') + 1i * double(TH.all_centrey(ch)');   % centred, y up (= lines_gap after +512 / 384 -)
        r = (double(TH.all_szx(ch)') + double(TH.all_szy(ch)')) / 4;
        sc = scan(z, r, EARLY(ch, :), mask, KS, SY, DISC, HX, HY, 'centred');
        tests(end + 1, :) = {M, sprintf('lines %s', AREAS_(a)), sc, numel(ch), nSt}; %#ok<SAGROW>
        % same lines sites, RF positions from the shapes true frame (sameobj cache of comp_nat:
        % V1 = RF files x true scale, V4 = THINGS mapped onto those V1 RFs), same screen
        Dk = load(fullfile(CACHE, sprintf('obs_%s_comp_nat.mat', M)), 'Dk'); s2 = Dk.Dk.site;
        [f_, i_] = ismember(ch, s2.ch(s2.area == a)); s2a = s2(s2.area == a, :);
        z2 = nan(numel(ch), 1); r2 = z2; z2(f_) = s2a.c(i_(f_)); r2(f_) = s2a.r(i_(f_));
        sc = scan(z2, r2, EARLY(ch, :), mask, KS, SY, DISC, HX, HY, 'centred');
        tests(end + 1, :) = {M, sprintf('lines %s shapes frame', AREAS_(a)), sc, nnz(f_), nSt}; %#ok<SAGROW>
        % as used in lines_gap.m now: THINGS for all sites, mapped by the THINGS -> shapes-frame fit
        q = find(s2.area >= 2); zt = double(TH.all_centrex(s2.ch(q))) + 1i * double(TH.all_centrey(s2.ch(q))); zt = zt(:);
        pp = [zt ones(numel(zt), 1)] \ s2.c(q);
        z3 = pp(1) * z + pp(2); z3(abs(z) > 1000) = NaN; r3 = abs(pp(1)) * r;
        sc = scan(z3, r3, EARLY(ch, :), mask, KS, SY, DISC, HX, HY, 'centred');
        tests(end + 1, :) = {M, sprintf('lines %s THINGS fit (new)', AREAS_(a)), sc, nnz(isfinite(z3)), nSt}; %#ok<SAGROW>
    end
end
% ---------------- report + figure
fig = figure('Units', 'centimeters', 'Position', [1 1 32 12], 'Color', 'w', 'Visible', 'off');
for i = 1:size(tests, 1)
    [M, nm, sc, nS, nSt] = tests{i, :};
    [b1, i1] = max(sc(:, 1)); [b2, i2] = max(sc(:, 2)); r1 = interp1(KS, sc(:, 1), 1);
    fprintf('%s %-22s %3d sites %3d stimuli: r at k = 1 (as analysed) %.3f; best k %.3f (r %.3f); y mirrored best k %.3f (r %.3f)\n', ...
        M, nm, nS, nSt, r1, KS(i1), b1, KS(i2), b2);
    ax = subplot(2, ceil(size(tests, 1) / 2), i); hold(ax, 'on');
    plot(ax, KS, sc(:, 1), 'k-', 'LineWidth', 1.3); plot(ax, KS, sc(:, 2), '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 1);
    xline(ax, 1, 'r:'); plot(ax, KS(i1), b1, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 3);
    title(ax, sprintf('%s %s\nbest k %.2f', M, nm, KS(i1)), 'FontSize', 7, 'FontWeight', 'normal', 'Interpreter', 'none');
    set(ax, 'FontSize', 6.5, 'TickDir', 'out'); if i == 1 || i == ceil(size(tests, 1) / 2) + 1, ylabel(ax, 'mean r (onset vs coverage)'); end
    xlabel(ax, 'k (x analysis frame)');
end
sgtitle(fig, 'Onset response (40-100 ms) vs object coverage of the RF, RF position scaled by k about the screen centre (black: y as analysed; grey: y mirrored; red: frame used)', 'FontSize', 8);
exportgraphics(fig, fullfile(OUTD, 'fv_scan.png'), 'Resolution', 200); close(fig);
save(fullfile(OUTD, 'fv.mat'), 'tests', 'KS', 'SY');
diary off

%% ===================================================================
function a = AREAS_(i)
L = {'V1', 'V4', 'IT'}; a = L{i};
end

function z = cplx(q)
z = double(q(1)) + 1i * double(q(2));
end

function sc = scan(z, r, resp, mask, KS, SY, DISC, HX, HY, ~)
% per k, y sign: Fisher-mean over sites of corr(onset response, RF coverage) across stimuli
z = z(:); r = r(:); ok = isfinite(z) & isfinite(r) & all(isfinite(resp), 2); z = z(ok); r = r(ok); resp = resp(ok, :);
nS = numel(z); nSt = size(mask, 3); sc = nan(numel(KS), numel(SY));
for si = 1:numel(SY)
    for ki = 1:numel(KS)
        c = KS(ki) * (real(z) + 1i * SY(si) * imag(z)); P = c + KS(ki) * r .* DISC.';
        col = round(real(P) + HX); row = round(HY - imag(P));
        okp = col >= 1 & col <= 2 * HX & row >= 1 & row <= 2 * HY;
        lin = sub2ind([2 * HY, 2 * HX], min(max(row, 1), 2 * HY), min(max(col, 1), 2 * HX));
        cov = zeros(nS, nSt);
        for j = 1:nSt, m = mask(:, :, j); cov(:, j) = mean(m(lin) & okp, 2); end
        rr = nan(nS, 1);
        for s = 1:nS, if std(cov(s, :)) > 0, rr(s) = corr(cov(s, :)', resp(s, :)'); end, end
        sc(ki, si) = tanh(mean(atanh(max(min(rr, 0.999), -0.999)), 'omitnan'));
    end
end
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
