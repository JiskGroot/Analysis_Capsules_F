%% fig4a_final.m
% Fig. 4a, final analysis (V1, 9 positions, monkey N).
%
% Estimate. m(site, cfg, pos) = attended - distractor normalized MUA, mean
% over WIN, per site, object configuration (class x rotation) and position.
% Profile from the two-way model m = a(site, cfg) + b(pos): positions are
% compared only within the same site and the same image configuration (not
% every array could be tested at every position). Absolute level = mean of
% the site offsets (each site's predicted mean over the 9 positions).
%
% Baseline. BASELINE = false (default): the conditions are randomly
% interleaved, so the pre-stimulus attended - distractor difference is zero
% in expectation and subtracting it only adds noise. BASELINE = true
% subtracts it per observation (as in the earlier versions); both are
% reported.
%
% Inference. Hierarchical bootstrap: sites are resampled, and within every
% (array, cfg, position, condition) cell the trials are resampled, the same
% trials for all sites of an array (sites recorded together share trial-to-
% trial noise). 95% CI = percentiles; P = two-sided, from the bootstrap SE
% (normal approximation), Holm-corrected over the 9 positions. Site-only
% bootstrap reported for comparison.
%
% Display. Time courses from the same model on 5-ms bins, Gaussian kernel
% with s.d. DISP_SD_MS, one ribbon per position (no interpolation between
% positions).
%
% Inputs (workspace, optional): MONKEY, SNR_TH, WIN, BASELINE, NBOOT,
% DISP_SD_MS, OUT_DIR, SAVE_TAG, SNR_AGG, NOISE_MAX, NORM, POS_FRAME (F)
% Output: fig4a_final_<M>.mat (+ check figure fig4a_final_check_<M>.png)

if ~exist('MONKEY', 'var'),     MONKEY = 'N'; end
if ~exist('SNR_TH', 'var'),     SNR_TH = 2; end
if ~exist('WIN', 'var'),        WIN = [200 500]; end
if ~exist('BASELINE', 'var'),   BASELINE = false; end
if ~exist('NBOOT', 'var'),      NBOOT = 2000; end
if ~exist('DISP_SD_MS', 'var'), DISP_SD_MS = 15; end
if ~exist('SNR_AGG', 'var'),    SNR_AGG = 'min'; end  % SNR over recording days: 'min' | 'max' (lines convention)
if ~exist('SAVE_TAG', 'var'),   SAVE_TAG = ''; end   % appended to output file names, e.g. '_snr07'
if ~exist('OUT_DIR', 'var'),    OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
DATA_ROOT = '\\vs03\vs03-vandc-2\Object_attention\Shapes\';
BIN_MS = 5;
nPos = 9;

% MONKEY = 'N', 'F' or 'NF' (pooled: each monkey preprocessed with its own
% SNR_TH(i), then one model over all sites; sites resampled within monkey)
MONKEYS = MONKEY;
SNR_THS = SNR_TH; if isscalar(SNR_THS), SNR_THS = repmat(SNR_THS, 1, numel(MONKEYS)); end
assert(numel(SNR_THS) == numel(MONKEYS), 'one SNR_TH per monkey');
Tpool = [];
for im_ = 1:numel(MONKEYS)
MONKEY = MONKEYS(im_); SNR_TH = SNR_THS(im_);
fprintf('--- monkey %s, SNR threshold %g ---\n', MONKEY, SNR_TH);
if MONKEY == 'N', task = 'Shapes_nat_9pos4'; else, task = 'nat_9pos4'; end
base = [DATA_ROOT 'monkey' MONKEY '\ObjAtt_' task];
cacheFile = fullfile(OUT_DIR, sprintf('fig4a_trials_cache_%s.mat', MONKEY));

%% trial-level cache: per array, trial labels, per-trial window and baseline
%% means (trials x 64), and 5-ms binned cell means for the time courses
if isfile(cacheFile)
    load(cacheFile);
else
    m_trials = matfile([base '_MUA_trials.mat']);
    ALLMAT = m_trials.ALLMAT;              % [trial array cones fg class angle cc pos correct day]
    m_norm = matfile([base '_normMUA.mat']);
    SNR_all = min(m_norm.SNR, [], 2);
    sz = size(m_norm, 'normMUA');
    tb = m_trials.tb; tb = double(tb(1:sz(3)));
    nB = floor(numel(tb) / BIN_MS);
    tbin = mean(reshape(tb(1:nB * BIN_MS), BIN_MS, nB), 1);
    inW = tb >= WIN(1) & tb <= WIN(2);
    inB = tb < 0;
    ok = ALLMAT(:, 9) == 1 & ALLMAT(:, 2) <= 8;
    key = round(ALLMAT(:, [5 6]) * 100) / 100;
    T = struct('array', {}, 'cfg', {}, 'tCfg', {}, 'tPos', {}, 'tFg', {}, 'W', {}, 'Bm', {}, ...
        'cellMean', {}, 'snr', {}, 'chans', {});
    for a = unique(ALLMAT(ok, 2))'
        f = find(ok & ALLMAT(:, 2) == a);
        [cfg, ~, tCfg] = unique(key(f, :), 'rows');
        chans = (64 * (a - 1) + 1):(64 * a);
        tic
        X = m_norm.normMUA(chans(1):chans(end), :, :);
        X = double(X(:, f, :));                                   % 64 x trials x t
        W = mean(X(:, :, inW), 3)';                               % trials x 64
        Bm = mean(X(:, :, inB), 3)';
        Xb = squeeze(mean(reshape(X(:, :, 1:nB * BIN_MS), 64, numel(f), BIN_MS, nB), 3));   % 64 x trials x nB
        cm_ = nan(64, size(cfg, 1), nPos, 2, nB, 'single');
        for c = 1:size(cfg, 1)
            for p = 1:nPos
                for fg = 1:2
                    r = tCfg == c & ALLMAT(f, 8) == p & ALLMAT(f, 4) == fg;
                    if any(r), cm_(:, c, p, fg, :) = reshape(mean(Xb(:, r, :), 2), 64, 1, 1, 1, nB); end
                end
            end
        end
        T(end + 1) = struct('array', a, 'cfg', cfg, 'tCfg', tCfg, 'tPos', ALLMAT(f, 8), 'tFg', ALLMAT(f, 4), ...
            'W', single(W), 'Bm', single(Bm), 'cellMean', cm_, 'snr', SNR_all(chans), 'chans', chans); %#ok<SAGROW>
        fprintf('  array %d: %d trials, %d configurations, %.0f s\n', a, numel(f), size(cfg, 1), toc);
        clear X Xb
    end
    save(cacheFile, 'T', 'tbin', 'WIN', '-v7.3');
end
tbin = double(tbin);

% site SNR: 'min' (default, as cached) or 'max' over recording days of the
% normMUA file's SNR; 'lines' is computed below from the trials themselves
assert(ismember(SNR_AGG, {'min', 'max', 'lines'}), 'unknown SNR_AGG %s', SNR_AGG);
if strcmp(SNR_AGG, 'max')
    m_norm = matfile([base '_normMUA.mat']);
    SNR_all = max(m_norm.SNR, [], 2);
    for k = 1:numel(T), T(k).snr = SNR_all(T(k).chans); end
end

%% monkey F: relabel positions by where the targeted RF really was
% The F RF files store y down; the 2024 generator read y up, so each
% stimulus's targeted RF sits at the mirror image of the designed one.
% fig4a_surface_true.m rebuilds the 9 positions per configuration and
% assigns the true RF to the nearest position along the arc (posT). Here
% every (array, configuration, designed position) gets that label; cell
% means of designed positions that merge are trial-weighted.
if ~exist('POS_FRAME', 'var'), POS_FRAME = 'true'; end    % 'true' | 'design' (F only)
if MONKEY == 'F' && strcmp(POS_FRAME, 'true')
    Gm = load(fullfile(OUT_DIR, 'fig4_proj_geom_F.mat')); Gg = Gm.G;
    PT = load(fullfile(OUT_DIR, 'fig4a_surface_true_F.mat'), 'posT');
    nChanged = 0; nCells = 0;
    for k = 1:numel(T)
        nC = size(T(k).cfg, 1);
        map = nan(nC, nPos);
        for c = 1:nC
            for q = 1:nPos
                ii = find(Gg.array == T(k).array & abs(Gg.angle - T(k).cfg(c, 2)) < 0.011 & Gg.pos == q);
                if isempty(ii), continue; end
                v = unique(PT.posT(ii));
                assert(numel(v) == 1, 'fg 1 and 2 disagree on the true position');
                map(c, q) = v;
            end
        end
        old = sub2ind([nC nPos], T(k).tCfg, T(k).tPos);
        newPos = map(old);
        assert(all(isfinite(newPos)), 'array %d: trials without a true position', T(k).array);
        cmN = nan(size(T(k).cellMean), 'single');
        for c = 1:nC
            for q = 1:nPos
                src = find(map(c, :) == q);
                for fg = 1:2
                    n = arrayfun(@(p_) sum(T(k).tCfg == c & T(k).tPos == p_ & T(k).tFg == fg), src);
                    if sum(n) == 0, continue; end
                    w = reshape(n / sum(n), 1, 1, 1, 1, 1, []);
                    X = T(k).cellMean(:, c, src(n > 0), fg, :);                % 64 x 1 x nsrc x 1 x nB
                    cmN(:, c, q, fg, :) = sum(X .* reshape(w(n > 0), 1, 1, [], 1, 1), 3);
                end
            end
        end
        nChanged = nChanged + sum(newPos ~= T(k).tPos); nCells = nCells + numel(newPos);
        T(k).tPos = newPos; T(k).cellMean = cmN;
    end
    fprintf('POS_FRAME = true: %d of %d trials relabelled to their true position\n', nChanged, nCells);
end

%% SNR as for the lines dataset (SNR_AGG = 'lines')
% Lines: SNR = (mean response - mean spontaneous) / s.d. of spontaneous over
% trials, for early (40-240 ms) and late (300-500 ms) x the colour of the
% curve on the RF, and the site keeps the highest of the four. Here the
% stimulus on the RF is the object at positions 2-4 or the object at
% positions 6-8 (after F relabelling), pooled over both attention conditions
% (trial-weighted). Spontaneous = per-trial mean before stimulus onset, all
% correct trials of the array.
if strcmp(SNR_AGG, 'lines')
    WIN_E = [40 240]; WIN_L = [300 500];
    OBJ = {2:4, 6:8};
    iE = tbin >= WIN_E(1) & tbin <= WIN_E(2);
    iL = tbin >= WIN_L(1) & tbin <= WIN_L(2);
    for k = 1:numel(T)
        nC = size(T(k).cfg, 1);
        nT = accumarray(sub2ind([nC nPos 2], T(k).tCfg, T(k).tPos, T(k).tFg), 1, [nC * nPos * 2 1]);
        nT = reshape(nT, 1, nC, nPos, 2);
        muS = mean(double(T(k).Bm), 1)';                          % 64 x 1
        sdS = std(double(T(k).Bm), 0, 1)';
        S4 = nan(64, 4); R4 = nan(64, 4);
        for o = 1:2
            w = zeros(1, nC, nPos, 2); w(1, :, OBJ{o}, :) = nT(1, :, OBJ{o}, :);
            if sum(w(:)) == 0, continue; end
            w = w / sum(w(:));
            for e = 1:2
                if e == 1, ii = iE; else, ii = iL; end
                r = mean(double(T(k).cellMean(:, :, :, :, ii)), 5);    % 64 x nC x pos x fg
                r(isnan(r)) = 0;
                R4(:, 2 * (o - 1) + e) = sum(r .* w, [2 3 4]);
                S4(:, 2 * (o - 1) + e) = (R4(:, 2 * (o - 1) + e) - muS) ./ sdS;
            end
        end
        T(k).snr4 = S4;
        T(k).snr = max(S4, [], 2, 'omitnan');
        T(k).muS = muS;
        T(k).scale = max(R4, [], 2, 'omitnan') - muS;           % lines: top condition response - spont
    end
    fprintf('SNR_AGG = lines: spontaneous window %g to %g ms (cache), early %d-%d, late %d-%d ms\n', ...
        min(tbin), 0, WIN_E, WIN_L);
end

%% noise outliers: drop sites whose spontaneous trial-to-trial s.d. exceeds
%% NOISE_MAX x the median over all channels of the monkey (artefact channels)
if ~exist('NOISE_MAX', 'var'), NOISE_MAX = Inf; end
sdAll = cell2mat(arrayfun(@(t) std(double(t.Bm), 0, 1)', T(:), 'UniformOutput', false));
sdMed = median(sdAll, 'omitnan');
nNoisy = 0;
for k = 1:numel(T)
    noisy = std(double(T(k).Bm), 0, 1)' > NOISE_MAX * sdMed;
    nNoisy = nNoisy + sum(noisy & T(k).snr >= SNR_TH);
    if any(noisy & T(k).snr >= SNR_TH)
        fprintf('  noise outlier: array %d channels %s excluded\n', T(k).array, mat2str(T(k).chans(noisy & T(k).snr >= SNR_TH)));
    end
    T(k).snr(noisy) = -Inf;
end
if isfinite(NOISE_MAX)
    fprintf('NOISE_MAX = %g x median spontaneous s.d. (%.3f): %d otherwise selected sites excluded\n', NOISE_MAX, sdMed, nNoisy);
end

%% per-site normalisation (NORM = 'lines'): (x - spont) / response scale,
%% scale = highest of the 4 SNR condition means - spont (as in the lines
%% decoders), so every site contributes in units of its own visual response
if ~exist('NORM', 'var'), NORM = 'none'; end
if strcmp(NORM, 'lines')
    assert(strcmp(SNR_AGG, 'lines'), 'NORM = lines needs SNR_AGG = lines');
    nBad = 0;
    for k = 1:numel(T)
        sc = T(k).scale; bad = ~isfinite(sc) | sc <= 0;
        nBad = nBad + sum(bad & T(k).snr >= SNR_TH);
        T(k).snr(bad) = -Inf; sc(bad) = NaN;
        T(k).W = single((double(T(k).W) - T(k).muS') ./ sc');
        T(k).Bm = single((double(T(k).Bm) - T(k).muS') ./ sc');
        T(k).cellMean = single((double(T(k).cellMean) - T(k).muS) ./ sc);
    end
    fprintf('NORM = lines: per-site (x - spont) / (top condition response - spont); %d selected sites without a positive scale dropped\n', nBad);
elseif strcmp(NORM, 'peak')
    % NORM = 'peak': divide every channel by the peak of its own average
    % response in this dataset (trial-weighted mean over all conditions,
    % Gaussian s.d. 10 ms, peak searched 0-300 ms), so the peak is 1. No
    % subtraction: normMUA is already 0 at baseline.
    sdB = 10 / BIN_MS; hB = ceil(3 * sdB);
    kG = exp(-0.5 * ((-hB:hB) / sdB) .^ 2); kG = kG / sum(kG);
    iPk = tbin >= 0 & tbin <= 300;
    nBad = 0; pkAll = [];
    for k = 1:numel(T)
        nC = size(T(k).cfg, 1);
        n = accumarray(sub2ind([nC nPos 2], T(k).tCfg, T(k).tPos, T(k).tFg), 1, [nC * nPos * 2 1]);
        w = reshape(n / sum(n), 1, nC, nPos, 2);
        cm = double(T(k).cellMean); cm(isnan(cm)) = 0;
        psth = conv2(reshape(sum(cm .* w, [2 3 4]), 64, []), kG, 'same');
        pk = max(psth(:, iPk), [], 2);
        bad = ~isfinite(pk) | pk <= 0;
        nBad = nBad + sum(bad & T(k).snr >= SNR_TH);
        T(k).snr(bad) = -Inf; pk(bad) = NaN;
        T(k).peak = pk;
        pkAll = [pkAll; pk(T(k).snr >= SNR_TH)]; %#ok<AGROW>
        T(k).W = single(double(T(k).W) ./ pk');
        T(k).Bm = single(double(T(k).Bm) ./ pk');
        T(k).cellMean = single(double(T(k).cellMean) ./ pk);
    end
    fprintf('NORM = peak: each channel / peak of its mean response (selected sites: median peak %.2f, 5-95%% %.2f-%.2f); %d dropped\n', ...
        median(pkAll), prctile(pkAll, 5), prctile(pkAll, 95), nBad);
elseif ~strcmp(NORM, 'none')
    error('unknown NORM %s', NORM);
end

for k = 1:numel(T)
    T(k).pass = T(k).snr >= SNR_TH;
    T(k).monkey = MONKEY;
    T(k).arrayId = T(k).array + 100 * (MONKEY == 'F');           % unique array id across monkeys
end
Tpool = [Tpool, T]; %#ok<AGROW>
end
T = Tpool; clear Tpool
MONKEY = MONKEYS; SNR_TH = SNR_THS;

%% observations (site, cfg, pos) and per-array cell bookkeeping
O = struct('site', [], 'grp', [], 'pos', [], 'arr', [], 'k', [], 'ch', [], 'cAtt', [], 'cDis', []);
site = 0; g = 0; siteMk = '';
for k = 1:numel(T)
    cellId = sub2ind([size(T(k).cfg, 1), nPos, 2], T(k).tCfg, T(k).tPos, T(k).tFg);
    T(k).cellId = cellId;
    nCell = size(T(k).cfg, 1) * nPos * 2;
    T(k).nCell = nCell;
    has = accumarray(cellId, 1, [nCell 1]) > 0;
    for ch = find(T(k).pass)'
        site = site + 1; siteMk(site) = T(k).monkey;
        for c = 1:size(T(k).cfg, 1)
            cA = sub2ind([size(T(k).cfg, 1), nPos, 2], c * ones(1, nPos), 1:nPos, 2 * ones(1, nPos));
            cD = sub2ind([size(T(k).cfg, 1), nPos, 2], c * ones(1, nPos), 1:nPos, ones(1, nPos));
            pp = find(has(cA) & has(cD))';
            if isempty(pp), continue; end
            g = g + 1;
            n = numel(pp);
            O.site = [O.site; site * ones(n, 1)]; O.grp = [O.grp; g * ones(n, 1)];
            O.pos = [O.pos; pp']; O.arr = [O.arr; T(k).arrayId * ones(n, 1)];
            O.k = [O.k; k * ones(n, 1)]; O.ch = [O.ch; ch * ones(n, 1)];
            O.cAtt = [O.cAtt; cA(pp)']; O.cDis = [O.cDis; cD(pp)'];
        end
    end
end
nSite = site; nObs = numel(O.pos);
% Y_MODE: 'diff' (fg2 - fg1, default), 'fg2' or 'fg1' (one condition's response level)
if ~exist('Y_MODE', 'var'), Y_MODE = 'diff'; end
O.mode = Y_MODE;
siteArr = accumarray(O.site, O.arr, [], @max);
sitesPerPos = arrayfun(@(p) numel(unique(O.site(O.pos == p))), 1:nPos);

% design (fixed): demeaned position dummies, per-site normal matrices
[~, ~, gi] = unique(O.grp);
D = full(sparse((1:nObs)', O.pos, 1, nObs, nPos));
Dm = D - grpMean(D, gi);
XtX = zeros(nPos, nPos, nSite);
for s = 1:nSite, r = O.site == s; XtX(:, :, s) = Dm(r, :)' * Dm(r, :); end
gW = grpMeanRows(D, gi);                    % groups x pos: share of each position in the group
gSite = accumarray(gi, O.site, [], @max);
sW = cell2mat(arrayfun(@(p) accumarray(gSite, gW(:, p), [nSite 1], @mean), 1:nPos, 'UniformOutput', false));

% observation values from cell means (window means, optionally baseline-corrected)
obsY = @(CM, CB) obsFromCells(CM, CB, O, BASELINE);
cellW = cell(1, numel(T)); cellB = cell(1, numel(T));
for k = 1:numel(T)
    G = sparse(T(k).cellId, 1:numel(T(k).cellId), 1, T(k).nCell, numel(T(k).cellId));
    G = spdiags(1 ./ max(sum(G, 2), 1), 0, T(k).nCell, T(k).nCell) * G;
    cellW{k} = G * double(T(k).W); cellB{k} = G * double(T(k).Bm);
end
Y = obsY(cellW, cellB);
[aW, bW] = fitAbs(Y, (1:nSite)', Dm, gi, XtX, O, sW, nSite);

% pre-stimulus window (t < 0): the same model on the baseline att - dist
Ybase = obsFromCells(cellB, cellB, O, false);
aBase = fitAbs(Ybase, (1:nSite)', Dm, gi, XtX, O, sW, nSite);
siteBase = accumarray([O.site O.pos], Ybase, [nSite nPos], @mean, NaN);   % raw per-site means over configurations
siteWin = accumarray([O.site O.pos], Y, [nSite nPos], @mean, NaN);

% the other baseline choice, for comparison
Yalt = obsFromCells(cellW, cellB, O, ~BASELINE);
aAlt = fitAbs(Yalt, (1:nSite)', Dm, gi, XtX, O, sW, nSite);

%% hierarchical bootstrap (sites + trials) and site-only bootstrap
rng(7);
bootH = zeros(nPos, NBOOT); bootS = zeros(nPos, NBOOT); bootHalt = zeros(nPos, NBOOT); bootB = zeros(nPos, NBOOT);
for i = 1:NBOOT
    cW = cell(1, numel(T)); cB = cW;
    for k = 1:numel(T)
        id = T(k).cellId; nt = numel(id);
        [ids, ord] = sort(id);
        starts = [1; find(diff(ids)) + 1]; ends = [starts(2:end) - 1; nt];
        cnt = ends - starts + 1;
        draw = zeros(nt, 1);
        for j = 1:numel(starts)
            draw(starts(j):ends(j)) = ord(starts(j) - 1 + randi(cnt(j), cnt(j), 1));
        end
        G = sparse(ids, draw, 1, T(k).nCell, nt);
        G = spdiags(1 ./ max(sum(G, 2), 1), 0, T(k).nCell, T(k).nCell) * G;
        cW{k} = G * double(T(k).W); cB{k} = G * double(T(k).Bm);
    end
    sIdx = [];                                             % sites resampled within each monkey
    for mk_ = unique(siteMk)
        ii_ = find(siteMk == mk_);
        sIdx = [sIdx; ii_(randi(numel(ii_), numel(ii_), 1))']; %#ok<AGROW>
    end
    bootH(:, i) = fitAbs(obsY(cW, cB), sIdx, Dm, gi, XtX, O, sW, nSite);
    bootHalt(:, i) = fitAbs(obsFromCells(cW, cB, O, ~BASELINE), sIdx, Dm, gi, XtX, O, sW, nSite);
    bootS(:, i) = fitAbs(Y, sIdx, Dm, gi, XtX, O, sW, nSite);
    bootB(:, i) = fitAbs(obsFromCells(cB, cB, O, false), sIdx, Dm, gi, XtX, O, sW, nSite);
end
ci = prctile(bootH, [2.5 97.5], 2);
se = std(bootH, 0, 2);
p = 2 * normcdf(-abs(aW) ./ se);
pHolm = holm(p);
seS = std(bootS, 0, 2);
seAlt = std(bootHalt, 0, 2);
ciAlt = prctile(bootHalt, [2.5 97.5], 2);
pAltHolm = holm(2 * normcdf(-abs(aAlt) ./ seAlt));
ciBase = prctile(bootB, [2.5 97.5], 2);
seBase = std(bootB, 0, 2);
pBase = 2 * normcdf(-abs(aBase) ./ seBase);
pBaseHolm = holm(pBase);
% joint test that all 9 baseline values are 0 (Wald, bootstrap covariance)
CB_ = cov(bootB');
chiBase = aBase' * pinv(CB_) * aBase;
pBaseAll = 1 - chi2cdf(chiBase, nPos);

% contrasts
CON = {'Attended - distractor object (2-4 vs 6-8)', [0 1 1 1 0 -1 -1 -1 0] / 3;
       'Attended object: border - centre (2,4 vs 3)', [0 .5 -1 .5 0 0 0 0 0];
       'Distractor object: border - centre (6,8 vs 7)', [0 0 0 0 0 .5 -1 .5 0];
       'Inner borders (4 vs 6)', [0 0 0 1 0 -1 0 0 0];
       'Background, attended side - distractor side (1 vs 9)', [1 0 0 0 0 0 0 0 -1];
       'Object at 2-4 (crocodile): attended - unattended', [0 1 1 1 0 0 0 0 0] / 3;
       'Object at 6-8 (monkey): attended - unattended', -[0 0 0 0 0 1 1 1 0] / 3;
       'Monkey effect - crocodile effect', -[0 1 1 1 0 1 1 1 0] / 3};
Cm = cell2mat(CON(:, 2));
con = Cm * aW; conCI = prctile(Cm * bootH, [2.5 97.5], 2);
conP = 2 * normcdf(-abs(con) ./ std(Cm * bootH, 0, 2));

%% time courses (same model on 5-ms bins, display only)
Yt = obsTime(T, O, BASELINE, tbin);
bt = pinv(Dm' * Dm) * (Dm' * (Yt - grpMean(Yt, gi)));
gYt = grpMeanRows(Yt, gi);
sYt = cell2mat(arrayfun(@(j) accumarray(gSite, gYt(:, j), [nSite 1], @mean), 1:size(gYt, 2), 'UniformOutput', false));
aT = bt + mean(sYt - sW * bt, 1);                          % pos x bins, unsmoothed
aTs = gsmooth(aT, DISP_SD_MS / BIN_MS);
pre = tbin >= -200 & tbin < 0;
preSD = std(aT(:, pre), 0, 2);                             % noise floor per position (unsmoothed bins)

%% report
fprintf('\nFig. 4a final  monkey %s  SNR(%s)>=%s  window %d-%d ms  baseline subtraction %d  %d bootstraps\n', ...
    MONKEY, SNR_AGG, mat2str(SNR_TH), WIN, BASELINE, NBOOT);
fprintf('  %d sites, %d observations; sites per position %s\n', nSite, nObs, mat2str(sitesPerPos));
fprintf('  pos | estimate [95%% CI]         P(Holm)   | SE hier. / site-only | other baseline (SE)   | pre-stim SD\n');
for q = 1:nPos
    fprintf('  %3d | %+.3f [%+.3f %+.3f]  %8.2g | %.4f / %.4f       | %+.3f (%.4f)       | %.3f\n', q, aW(q), ...
        ci(q, :), pHolm(q), se(q), seS(q), aAlt(q), seAlt(q), preSD(q));
end
fprintf('  baseline (pre-stimulus) att - dist per position: %s\n', mat2str(round(aBase' * 1000) / 1000));
fprintf('  baseline Holm P: %s; joint test all 0: chi2(%d) = %.1f, P = %.2g\n', mat2str(pBaseHolm', 2), nPos, chiBase, pBaseAll);
for i = 1:size(CON, 1)
    fprintf('  %-52s %+.3f [%+.3f %+.3f]  P = %.2g\n', CON{i, 1}, con(i), conCI(i, :), conP(i));
end

save(fullfile(OUT_DIR, sprintf('fig4a_final_%s%s.mat', MONKEY, SAVE_TAG)), 'aW', 'ci', 'se', 'p', 'pHolm', 'seS', ...
    'aAlt', 'seAlt', 'CON', 'con', 'conCI', 'conP', 'aT', 'aTs', 'tbin', 'preSD', 'sitesPerPos', 'nSite', ...
    'siteArr', 'siteMk', 'Y_MODE', 'WIN', 'SNR_TH', 'SNR_AGG', 'NOISE_MAX', 'NORM', 'aBase', 'ciBase', 'seBase', 'pBase', ...
    'pBaseHolm', 'chiBase', 'pBaseAll', 'siteBase', 'siteWin', 'ciAlt', 'pAltHolm', 'BASELINE', 'NBOOT', 'DISP_SD_MS', 'BIN_MS');
if any(MONKEY == 'F'), fprintf('  saved with POS_FRAME = %s\n', POS_FRAME); end

% check figure: time course per position with the noise floor
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 7], ...
    'DefaultAxesFontName', 'Arial', 'DefaultAxesFontSize', 6, 'DefaultTextFontSize', 6, ...
    'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off');
tK = tbin >= -100 & tbin <= 500;
for q = 1:nPos
    ax = subplot(2, 5, q); hold(ax, 'on');
    fill(ax, [-100 500 500 -100], 2 * preSD(q) * [-1 -1 1 1] / sqrt(DISP_SD_MS / BIN_MS * 2.5), [.85 .85 .85], ...
        'EdgeColor', 'none');
    plot(ax, tbin(tK), aT(q, tK), 'Color', [.7 .7 .7], 'LineWidth', 0.3);
    plot(ax, tbin(tK), aTs(q, tK), 'k', 'LineWidth', 1);
    yline(ax, 0); xline(ax, 0, ':');
    plot(ax, WIN, [1 1] * aW(q), 'Color', [0.85 0.45 0.1], 'LineWidth', 1.5);
    set(ax, 'XLim', [-100 500], 'YLim', [-0.3 0.2]);
    title(ax, sprintf('Pos %d (%d sites)', q, sitesPerPos(q)), 'FontWeight', 'normal');
end
exportgraphics(fig, fullfile(OUT_DIR, sprintf('fig4a_final_check_%s%s.png', MONKEY, SAVE_TAG)), 'Resolution', 200);

%% helpers
function Y = obsFromCells(CW, CB, O, useBase)
Y = zeros(numel(O.pos), 1);
for k = unique(O.k)'
    r = O.k == k;
    ia = sub2ind(size(CW{k}), O.cAtt(r), O.ch(r));
    id = sub2ind(size(CW{k}), O.cDis(r), O.ch(r));
    switch O.mode
        case 'fg2', y = CW{k}(ia); yb = CB{k}(ia);
        case 'fg1', y = CW{k}(id); yb = CB{k}(id);
        otherwise,  y = CW{k}(ia) - CW{k}(id); yb = CB{k}(ia) - CB{k}(id);
    end
    if useBase, y = y - yb; end
    Y(r) = y;
end
end

function Yt = obsTime(T, O, useBase, tbin)
Yt = zeros(numel(O.pos), numel(tbin));
for k = unique(O.k)'
    r = find(O.k == k);
    nC = size(T(k).cfg, 1);
    [cA, pA, ~] = ind2sub([nC 9 2], O.cAtt(r));
    for j = 1:numel(r)
        c2 = squeeze(double(T(k).cellMean(O.ch(r(j)), cA(j), pA(j), 2, :)))';
        c1 = squeeze(double(T(k).cellMean(O.ch(r(j)), cA(j), pA(j), 1, :)))';
        switch O.mode
            case 'fg2', d = c2;
            case 'fg1', d = c1;
            otherwise,  d = c2 - c1;
        end
        if useBase, d = d - mean(d(tbin < 0)); end
        Yt(r(j), :) = d;
    end
end
end

function [a, b] = fitAbs(Y, sIdx, Dm, gi, XtX, O, sW, nSite)
Yd = Y - grpMean(Y, gi);
XtY = zeros(size(Dm, 2), nSite);
for q = 1:size(Dm, 2), XtY(q, :) = accumarray(O.site, Dm(:, q) .* Yd, [nSite 1])'; end
b = pinv(sum(XtX(:, :, sIdx), 3)) * sum(XtY(:, sIdx), 2);
gY = accumarray(gi, Y, [], @mean);
gSite = accumarray(gi, O.site, [], @max);
sY = accumarray(gSite, gY, [nSite 1], @mean);
a = b + mean(sY(sIdx) - sW(sIdx, :) * b);
end

function M = grpMean(X, gi)
M = grpMeanRows(X, gi);
M = M(gi, :);
end

function S = grpMeanRows(X, gi)
S = zeros(max(gi), size(X, 2));
for j = 1:size(X, 2), S(:, j) = accumarray(gi, X(:, j), [], @mean); end
end

function y = gsmooth(x, sdBins)
h = ceil(3 * sdBins);
k = exp(-0.5 * ((-h:h) / sdBins) .^ 2);
y = zeros(size(x));
for r = 1:size(x, 1)
    num = conv(x(r, :), k, 'same');
    den = conv(ones(1, size(x, 2)), k, 'same');            % normalised at the edges
    y(r, :) = num ./ den;
end
end

function ph = holm(p)
[~, ord] = sort(p(:));
k = numel(p);
ph = zeros(size(p));
ph(ord) = min(1, cummax((k - (1:k)' + 1) .* p(ord)));
end
