%% fig4b_grid_field.m
% Grid dataset (back_grid_half_NEW1, full objects): late attentional
% modulation over the picture, monkeys N and F separately and pooled with
% equal weight per monkey.
%
% Design: one picture (monkey = class 2, crocodile) translated over 60 grid
% positions; fg 2 = monkey traced (attended), fg 1 = crocodile traced. The
% crocodile has a main placement (cfg 1) and, in a few layouts, a mirrored
% one; only cfg 1 layouts are used, so both animals sit at fixed places in
% the picture frame (monkey template coordinates).
%
% RFs: every V1 site of every array, at its true RF from grid_rf_check.m
% (2024 RF maps; F y flipped; scale fitted on the grid's early responses;
% per-array shifts where the data clearly require them; arrays whose RFs
% the early responses cannot localise are left out).
% Sites: SNR as for the lines data, max over (early 40-100 / late 200-500)
% x (RF on monkey / RF on crocodile), pooled over attention conditions;
% N > 0.7, F > 0.5; channels with spontaneous s.d. > 5x the median removed.
%
% Value per site x layout: response with the monkey attended - with the
% crocodile attended, 200-500 ms (normalized MUA, no baseline correction).
% Regions (RF disc of radius r): on the monkey, on the crocodile (centre on
% the animal, disc not reaching the other animal), background near the
% monkey / near the crocodile (disc clear of both, centre within NEAR_DEG of
% that animal's outline and nearer to it), far background; discs touching
% both animals are excluded.
% Statistics per region: site means, hierarchical bootstrap (trials within
% each stimulus, shared by all sites, and sites); pooled = mean of the two
% monkeys, bootstraps combined pairwise.
% Output: results/fig4/grid_field/grid_field.mat (+ log)

if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
SNR_TH = struct('N', 0.7, 'F', 0.5); NOISE_MAX = 5;
if ~exist('NBOOT', 'var'), NBOOT = 1000; end
NEAR_DEG = 1; PPD = 25.62;
PIX = 4;                       % map grid, template units (1 unit = 0.7 screen px)
KERNEL_PX = 12;                % Gaussian s.d. of the map, screen px (~0.5 deg)
MIN_W = 4;                     % kernel weight (observations) for full opacity
OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4\grid_field';
DP = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
if ~isfolder(OUT_DIR), mkdir(OUT_DIR); end
HX = 512; HY = 384;
[gx, gy] = meshgrid(linspace(-1, 1, 7)); DISC = gx(gx .^ 2 + gy .^ 2 <= 1) + 1i * gy(gx .^ 2 + gy .^ 2 <= 1);
FRm = load(fullfile(DP, 'grid_rf_frame.mat')); FR = FRm.FR;
% FRAME: 'fitted' (default; grid_rf_check.m: fitted scale, per-array shifts, unlocalised arrays out)
%        'noshift'   (assumed frame: k0, sign as before, no shifts, all arrays)
%        'wrongsign' (k0 with the y sign inverted, no shifts, all arrays) - control
if ~exist('FRAME', 'var'), FRAME = 'fitted'; end
if ~strcmp(FRAME, 'fitted'), NBOOT = 0; end
% RF_MODE: 'site'  per-site RFs from the 2024 maps (only channels with a map entry)
%          'array' every channel of an array at the array's RF centre (grid_array_rf.m; fitted centre
%                  used when it improves the early-response fit by >= 0.03, else the map centre)
% SNR_RULE: 'lines' (as the curve-tracing data) | 'day5' (min-over-days normMUA SNR >= 5, as Paolo)
% TARGET_ONLY: only the targeted array (as Paolo)
if ~exist('RF_MODE', 'var'), RF_MODE = 'site'; end
% REGION_RULE: 'centre' RF centre on an animal, disc not touching the other one
%              'pure'   >= PURE_FRAC of the RF disc on one animal, none on the other;
%                       background = disc clear of both; other RFs excluded
% MAP_MODE:    'point'     value at the RF centre, Gaussian KERNEL_PX
%              'footprint' value spread over the RF disc, light Gaussian FP_SMOOTH_PX;
%                          opacity from the number of RF footprints covering a point (MIN_COVER)
if ~exist('REGION_RULE', 'var'), REGION_RULE = 'centre'; end
if ~exist('PURE_FRAC', 'var'), PURE_FRAC = 0.75; end
if ~exist('MAP_MODE', 'var'), MAP_MODE = 'point'; end
if ~exist('FP_SMOOTH_PX', 'var'), FP_SMOOTH_PX = 6; end
if ~exist('MIN_COVER', 'var'), MIN_COVER = 10; end
if ~exist('SNR_RULE', 'var'), SNR_RULE = 'lines'; end
if ~exist('TARGET_ONLY', 'var'), TARGET_ONLY = false; end
if ~exist('OUT_TAG', 'var'), OUT_TAG = ''; end
if strcmp(RF_MODE, 'array'), ARm = load(fullfile(DP, 'grid_array_rf.mat')); end
REG = {'on monkey', 'on crocodile', 'bg near monkey', 'bg near crocodile', 'bg far (nearer animal)'};
rng(11);
RES = struct();

for M = MONKEYS
    R = load(fullfile(DP, sprintf('resp_%s_back_grid_half_NEW1.mat', M)));
    G = load(fullfile(DP, sprintf('cov_%s_back_grid_half_NEW1.mat', M)), 'site', 'info');
    TPL = G.info.TPL; st = R.stim; nS = height(st); f = FR.(M);

    % ---- true RFs ----
    site = G.site;
    raw = site.c / G.info.k; rr = abs(site.r / G.info.k);
    [ia, ja] = ismember(site.array, f.arrays);
    switch FRAME
        case 'fitted'
            keepA = ia & f.keep(max(ja, 1))';
            shift = zeros(height(site), 1); shift(ia) = f.shift(ja(ia));
            kF = f.k; syF = f.sy;
        case 'noshift', keepA = true(height(site), 1); shift = zeros(height(site), 1); kF = f.k0; syF = f.sy0;
        case 'wrongsign', keepA = true(height(site), 1); shift = zeros(height(site), 1); kF = f.k0; syF = -f.sy0;
    end
    c = kF * (real(raw) + 1i * syF * imag(raw)) + shift; r = kF * rr;
    site.c = c; site.r = r;
    site = site(keepA & isfinite(c), :);
    if strcmp(RF_MODE, 'array')
        A_ = ARm.AR.(M); A_ = A_([A_.keep]);
        rMin = median([A_.radius]);
        chs = []; arrs = []; cs = []; rs = [];
        for q = 1:numel(A_)
            ctr = A_(q).start; if A_(q).r - A_(q).r0 >= 0.03, ctr = A_(q).centre; end
            ch_ = 64 * (A_(q).array - 1) + (1:64)';
            chs = [chs; ch_]; arrs = [arrs; A_(q).array * ones(64, 1)]; %#ok<AGROW>
            cs = [cs; ctr * ones(64, 1)]; rs = [rs; max(A_(q).radius, rMin / 2) * ones(64, 1)]; %#ok<AGROW>
        end
        site = table(chs, arrs, cs, rs, 'VariableNames', {'ch', 'array', 'c', 'r'});
    end
    if TARGET_ONLY, site = site(site.array == G.info.arrays, :); end

    % ---- stimulus means (trial-weighted) ----
    nT = numel(R.trialStim);
    cnt = accumarray(R.trialStim, 1, [nS 1]);
    Avg = spdiags(1 ./ max(cnt, 1), 0, nS, nS) * sparse(R.trialStim, 1:nT, 1, nS, nT);
    Lt = double(R.Wlate) * Avg'; Er = double(R.Wearly) * Avg'; Bs = double(R.Wbase) * Avg';

    % ---- main configuration, layouts = (fg 2, fg 1) pairs ----
    main = ~st.refl;
    key = round([real(st.bP) imag(st.bP)] * 10);
    i2 = find(main & st.fg == 2); i1 = find(main & st.fg == 1);
    [ok, loc] = ismember(key(i2, :), key(i1, :), 'rows');
    pairs = [i2(ok), i1(loc(ok))]; nL = size(pairs, 1);
    aP = st.aP(pairs(1, 1));
    % picture frame (monkey template coordinates): both animals fixed
    j0 = pairs(1, 1);
    Smain = (st.aS(j0) * TPL(1).w + st.bS(j0) - st.bP(j0)) / aP;
    Pw = TPL(2).w;
    % the two conditions of a layout must show the same picture at the same place
    assert(all(abs(st.bP(pairs(:, 1)) - st.bP(pairs(:, 2))) < 1e-6) && all(abs(st.bS(pairs(:, 1)) - st.bS(pairs(:, 2))) < 1e-6) ...
        && all(abs(st.aS(pairs(:, 1)) - st.aS(pairs(:, 2))) < 1e-9) && all(st.refl(pairs(:, 1)) == st.refl(pairs(:, 2))), ...
        'fg 1 / fg 2 pair with different geometry');
    assert(all(abs((st.aS(pairs(:, 1)) - st.aS(j0))) < 1e-9) && ...
        all(abs((st.bS(pairs(:, 1)) - st.bP(pairs(:, 1))) - (st.bS(j0) - st.bP(j0))) < 1e-6), 'cfg 1 not fixed');

    % ---- per site x layout: picture position, region ----
    nSite = height(site);
    W = (site.c - st.bP(pairs(:, 1)).') / aP;                     % nSite x nL, template units
    Rt = repmat(site.r / aP, 1, nL);
    inP = inpolygon(real(W), imag(W), real(Pw), imag(Pw));
    inS = inpolygon(real(W), imag(W), real(Smain), imag(Smain));
    Dk = W(:) + Rt(:) .* DISC.';                                   % disc samples
    dP = reshape(any(reshape(inpolygon(real(Dk(:)), imag(Dk(:)), real(Pw), imag(Pw)), size(Dk)), 2), size(W));
    dS = reshape(any(reshape(inpolygon(real(Dk(:)), imag(Dk(:)), real(Smain), imag(Smain)), size(Dk)), 2), size(W));
    dstP = reshape(min(abs(W(:) - Pw(:).'), [], 2), size(W)) * abs(aP) / PPD;   % deg to outline (all vertices)
    dstS = reshape(min(abs(W(:) - Smain(:).'), [], 2), size(W)) * abs(aP) / PPD;
    fP = reshape(mean(reshape(inpolygon(real(Dk(:)), imag(Dk(:)), real(Pw), imag(Pw)), size(Dk)), 2), size(W));
    fS = reshape(mean(reshape(inpolygon(real(Dk(:)), imag(Dk(:)), real(Smain), imag(Smain)), size(Dk)), 2), size(W));
    reg = zeros(size(W));
    if strcmp(REGION_RULE, 'pure')
        reg(fP >= PURE_FRAC & ~dS) = 1; reg(fS >= PURE_FRAC & ~dP) = 2;
    else
        reg(inP & ~dS) = 1; reg(inS & ~dP) = 2;
    end
    clr = ~dP & ~dS;
    % NEAR_RULE 'centre': RF centre within NEAR_DEG of the outline (band r..NEAR_DEG, empty for RFs > NEAR_DEG)
    %           'edge'  : RF edge within NEAR_DEG of the outline (same band width for every RF size)
    if ~exist('NEAR_RULE', 'var'), NEAR_RULE = 'centre'; end
    if strcmp(NEAR_RULE, 'edge')
        rDeg = repmat(site.r / PPD, 1, nL);
        nP = dstP - rDeg; nS_ = dstS - rDeg;
    else
        nP = dstP; nS_ = dstS;
    end
    reg(clr & nP < NEAR_DEG & dstP <= dstS) = 3;
    reg(clr & nS_ < NEAR_DEG & dstS < dstP) = 4;
    reg(clr & reg == 0) = 5;                                       % far background
    reg(dP & dS) = 0;                                              % RF reaches both animals: excluded

    % ---- site selection: SNR as for the lines data ----
    sp = double(R.Wbase(site.ch, :)); muS = mean(sp, 2); sdS = std(sp, 0, 2);
    S4 = nan(nSite, 4);
    for o = 1:2
        for e = 1:2
            if e == 1, X = Er; else, X = Lt; end
            v = nan(nSite, 1);
            for s = 1:nSite
                Ls = pairs(reg(s, :) == o, :);
                if isempty(Ls), continue; end
                w_ = cnt(Ls(:)); v(s) = sum(X(site.ch(s), Ls(:))' .* w_) / sum(w_);
            end
            S4(:, 2 * (o - 1) + e) = (v - muS) ./ sdS;
        end
    end
    snr = max(S4, [], 2, 'omitnan');
    noisy = sdS > NOISE_MAX * median(sdS);
    if strcmp(SNR_RULE, 'day5'), snr = R.SNR_day(site.ch); SNR_TH.(M) = 5; end
    sel = snr >= SNR_TH.(M) & ~noisy;
    fprintf('\nmonkey %s: %d layouts (main configuration), %d sites with localised RFs, %d pass SNR > %.1f, %d noise outliers removed\n', ...
        M, nL, nSite, sum(snr >= SNR_TH.(M)), SNR_TH.(M), sum(snr >= SNR_TH.(M) & noisy));
    site = site(sel, :); W = W(sel, :); reg = reg(sel, :); nSite = height(site);
    dstP = dstP(sel, :); dstS = dstS(sel, :); dP = dP(sel, :); dS = dS(sel, :);
    % map observations: every RF that does not reach both animals (occlusion differs between conditions there);
    % reference animal = the animal the RF touches, else the nearer one
    keepMap = ~(dP & dS);
    sgnMap = ones(size(W)); sgnMap((dS & ~dP) | (~dP & ~dS & dstS < dstP)) = -1; sgnMap(~keepMap) = NaN;
    % reference animal per observation: the animal under the RF, or for background RFs the nearer one
    % sgn = +1: monkey (fg 2 = monkey target), -1: crocodile (fg 1 = crocodile target)
    sgn = ones(size(reg));
    sgn(reg == 2 | reg == 4) = -1;
    sgn(reg == 5 & dstS < dstP) = -1;
    sgn(reg == 0) = NaN;

    % ---- values ----
    mRec = Lt(site.ch, pairs(:, 1)) - Lt(site.ch, pairs(:, 2));       % as recorded: monkey target - crocodile target
    mv = mRec .* sgn;                                                % reference animal target - other animal target
    ev = ((Er(site.ch, pairs(:, 1)) - Bs(site.ch, pairs(:, 1))) + (Er(site.ch, pairs(:, 2)) - Bs(site.ch, pairs(:, 2)))) / 2;
    % sampling variance of every observation (trial-to-trial variance of the two stimulus means)
    if ~exist('WEIGHT', 'var'), WEIGHT = 'none'; end      % 'none' | 'ivar' (inverse-variance weights per site and region)
    Q2 = (double(R.Wlate(site.ch, :)) .^ 2) * Avg';
    nTr_ = cnt(:)';
    vTr = max(Q2 - Lt(site.ch, :) .^ 2, 0) .* (nTr_ ./ max(nTr_ - 1, 1));           % trial variance per stimulus
    vMean = vTr ./ max(nTr_, 1);                                                      % variance of the stimulus mean
    vm = vMean(:, pairs(:, 1)) + vMean(:, pairs(:, 2));                               % variance of each observation
    [regMean, siteReg, siteW] = regionMeans(mv, reg, vm, WEIGHT);
    fprintf('  %d sites; observations per region %s; weighting %s\n', nSite, mat2str(arrayfun(@(q) sum(reg(:) == q), 1:5)), WEIGHT);
    if strcmp(WEIGHT, 'ivar')
        nEff = arrayfun(@(q) sum(siteW(:, q), 'omitnan') ^ 2 / sum(siteW(:, q) .^ 2, 'omitnan'), 1:5);
        fprintf('  effective number of sites per region %s (of %s)\n', mat2str(round(nEff)), mat2str(sum(~isnan(siteReg), 1)));
    end

    % ---- hierarchical bootstrap ----
    grp = R.trialStim;
    [gs, ord] = sort(grp); st_ = [1; find(diff(gs)) + 1]; en_ = [st_(2:end) - 1; nT];
    boot = nan(NBOOT, 5);
    WL = double(R.Wlate(site.ch, :));
    for b = 1:NBOOT
        draw = zeros(nT, 1);
        for q = 1:numel(st_)
            n_ = en_(q) - st_(q) + 1;
            draw(st_(q):en_(q)) = ord(st_(q) - 1 + randi(n_, n_, 1));
        end
        Ab = sparse(gs, draw, 1, nS, nT); Ab = spdiags(1 ./ max(sum(Ab, 2), 1), 0, nS, nS) * Ab;
        Lb = WL * Ab';
        mb = (Lb(:, pairs(:, 1)) - Lb(:, pairs(:, 2))) .* sgn;
        [~, srb] = regionMeans(mb, reg, vm, WEIGHT);
        si = randi(nSite, nSite, 1);
        wb = siteW(si, :); xb = srb(si, :); okb = ~isnan(xb) & ~isnan(wb);
        wb(~okb) = 0; xb(~okb) = 0;
        boot(b, :) = sum(wb .* xb, 1) ./ sum(wb, 1);                 % weights fixed from the full data
    end
    if NBOOT > 0
        se = std(boot, 0, 1); ci = prctile(boot, [2.5 97.5], 1)'; p = 2 * normcdf(-abs(regMean) ./ se);
    else
        se = nan(1, 5); ci = nan(5, 2); p = nan(1, 5);
    end
    for q = 1:5
        fprintf('  %-18s %+.3f [%+.3f %+.3f]  P = %.2g  (%d sites)\n', REG{q}, regMean(q), ci(q, :), p(q), sum(~isnan(siteReg(:, q))));
    end

    % per array (site means, no CI)
    for aa = unique(site.array)'
        sa = site.array == aa;
        fprintf('    array %d (%2d sites): %s\n', aa, sum(sa), mat2str(round(mean(siteReg(sa, :), 1, 'omitnan') * 1000) / 1000));
    end

    % ---- kernel map in the picture frame ----
    RES.(M) = struct('W', W, 'm', mv, 'mRec', mRec, 'ev', ev, 'sgn', sgn, 'reg', reg, 'keepMap', keepMap, ...
        'mMap', mRec .* sgnMap, 'vm', vm, 'rad', repmat(site.r, 1, nL), 'regMean', regMean, 'ci', ci, 'p', p, 'se', se, 'boot', boot, ...
        'nSite', nSite, 'arrays', unique(site.array)', 'siteArray', site.array, 'Pw', Pw, 'Smain', Smain, 'aP', aP, 'siteReg', siteReg);
end

% ---- maps on a common grid ----
allW = [];
for M = MONKEYS, allW = [allW; RES.(M).W(:)]; end %#ok<AGROW>
Pw = RES.(MONKEYS(1)).Pw; Smain = RES.(MONKEYS(1)).Smain; aP = RES.(MONKEYS(1)).aP;
xr = prctile(real(allW), [1 99]); yr = prctile(imag(allW), [1 99]);
xv = floor(xr(1)):PIX:ceil(xr(2)); yv = floor(yr(1)):PIX:ceil(yr(2));
sdU = KERNEL_PX / abs(aP); h = ceil(3 * sdU / PIX); kk = exp(-0.5 * ((-h:h) * PIX / sdU) .^ 2);
bl = @(Z) conv2(conv2(Z, kk, 'same'), kk', 'same');
sdF = FP_SMOOTH_PX / abs(aP); hF = ceil(3 * sdF / PIX); kF_ = exp(-0.5 * ((-hF:hF) * PIX / sdF) .^ 2);
blF = @(Z) conv2(conv2(Z, kF_, 'same'), kF_', 'same');
for M = MONKEYS
    Wm = RES.(M).W(:);
    if strcmp(MAP_MODE, 'footprint'), keep = RES.(M).keepMap(:); else, keep = RES.(M).reg(:) > 0; end
    ci_ = round((real(Wm) - xv(1)) / PIX) + 1; ri_ = round((imag(Wm) - yv(1)) / PIX) + 1;
    okk = keep & ci_ >= 1 & ci_ <= numel(xv) & ri_ >= 1 & ri_ <= numel(yv);
    if strcmp(MAP_MODE, 'footprint')
        % spread every observation over its RF disc (grouped by radius in grid cells), then a light Gaussian
        rc = round(abs(RES.(M).rad(:)) / abs(aP) / PIX);
        acc = @(v) footprint(v, ri_, ci_, okk, rc, [numel(yv) numel(xv)], blF);
        Wt = acc(ones(size(Wm))); WT.(M) = Wt;                     % coverage (number of RF footprints)
        if strcmp(WEIGHT, 'ivar'), wo = 1 ./ max(RES.(M).vm(:), eps); else, wo = ones(size(Wm)); end
        Ww = acc(wo);
        kmap = @(v) acc(v .* wo) ./ max(Ww, eps);                  % (reliability-)weighted mean over RF footprints
        MAP.(M) = kmap(RES.(M).mMap(:));
        MAPREC.(M) = kmap(RES.(M).mRec(:));
        MAPE.(M) = kmap(RES.(M).ev(:));
    else
        Nn = accumarray([ri_(okk) ci_(okk)], 1, [numel(yv) numel(xv)]);
        Wt = bl(Nn); WT.(M) = Wt;
        kmap = @(v) bl(accumarray([ri_(okk) ci_(okk)], v(okk), [numel(yv) numel(xv)])) ./ max(Wt, eps);
        MAP.(M) = kmap(RES.(M).m(:));                % reference animal target - other animal target
        MAPREC.(M) = kmap(RES.(M).mRec(:));          % monkey target - crocodile target (as recorded)
        MAPE.(M) = kmap(RES.(M).ev(:));              % early visual response 40-100 ms (RF check)
    end
end
if strcmp(MAP_MODE, 'footprint'), MIN_W = MIN_COVER; end
if all(isfield(MAP, {'N', 'F'})), MAP.EQ = (MAP.N + MAP.F) / 2; MAPREC.EQ = (MAPREC.N + MAPREC.F) / 2; WT.EQ = min(WT.N, WT.F); end

% pooled region statistics (equal weight)
if NBOOT == 0, RES.N.boot = nan(1, 5); RES.F.boot = nan(1, 5); end
if ~isfield(RES, 'N') || ~isfield(RES, 'F')
    save(fullfile(OUT_DIR, sprintf('grid_field%s.mat', OUT_TAG)), 'RES', 'MAP', 'MAPREC', 'MAPE', 'WT', 'xv', 'yv', 'Pw', 'Smain', 'aP', ...
        'REG', 'MIN_W', 'KERNEL_PX', 'NEAR_DEG', 'SNR_TH', 'PPD', 'RF_MODE', 'SNR_RULE', 'TARGET_ONLY');
    return
end
eq = (RES.N.regMean + RES.F.regMean) / 2;
beq = (RES.N.boot + RES.F.boot) / 2;
RES.EQ = struct('regMean', eq, 'ci', prctile(beq, [2.5 97.5], 1)', 'se', std(beq, 0, 1), ...
    'p', 2 * normcdf(-abs(eq) ./ std(beq, 0, 1)));
fprintf('\nPooled (monkeys weighted equally):\n');
for q = 1:5, fprintf('  %-18s %+.3f [%+.3f %+.3f]  P = %.2g\n', REG{q}, eq(q), RES.EQ.ci(q, :), RES.EQ.p(q)); end

if strcmp(FRAME, 'fitted'), fn = sprintf('grid_field%s.mat', OUT_TAG); else, fn = sprintf('grid_field_%s%s.mat', FRAME, OUT_TAG); end
save(fullfile(OUT_DIR, fn), 'FRAME', 'RF_MODE', 'SNR_RULE', 'TARGET_ONLY', 'RES', 'MAP', 'MAPREC', 'MAPE', 'WT', 'xv', 'yv', 'Pw', 'Smain', 'aP', 'REG', 'MIN_W', ...
    'KERNEL_PX', 'NEAR_DEG', 'SNR_TH', 'PPD');

function Z = footprint(v, ri, ci, ok, rc, sz, blF)
% sum of v over RF discs: centres accumulated per radius, convolved with a disc of that radius
Z = zeros(sz);
v = v(:); v(isnan(v)) = 0;
for rr = unique(rc(ok))'
    s = ok & rc == rr;
    A = accumarray([ri(s) ci(s)], v(s), sz);
    [dx, dy] = meshgrid(-max(rr, 1):max(rr, 1)); D = double(dx .^ 2 + dy .^ 2 <= max(rr, 1) ^ 2);
    Z = Z + conv2(A, D, 'same');
end
Z = blF(Z);
end

function [regMean, siteReg, siteW] = regionMeans(mv, reg, vm, mode)
% site mean per region (over that site's layouts), then mean over sites;
% mode 'ivar': sites weighted by 1 / sampling variance of their region mean
if nargin < 4, mode = 'none'; end
siteReg = nan(size(mv, 1), 5); siteW = nan(size(mv, 1), 5);
for q = 1:5
    in_ = reg == q;
    m_ = mv; m_(~in_) = NaN;
    siteReg(:, q) = mean(m_, 2, 'omitnan');
    nq = sum(in_, 2);
    if strcmp(mode, 'ivar')
        v_ = vm; v_(~in_) = 0;
        vs = sum(v_, 2) ./ max(nq, 1) .^ 2;                       % variance of the site's region mean
        siteW(:, q) = 1 ./ vs;
    else
        siteW(:, q) = 1;
    end
    siteW(nq == 0, q) = NaN;
end
ok_ = ~isnan(siteReg) & ~isnan(siteW);
w_ = siteW; w_(~ok_) = 0; x_ = siteReg; x_(~ok_) = 0;
regMean = sum(w_ .* x_, 1) ./ sum(w_, 1);
end
